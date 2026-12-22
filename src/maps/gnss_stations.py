"""GNSS station-map features from a GNSS-IR station config and its screening result.

Inputs are the JSON files written by ``scripts/build_gnss_station_config.py``
(station config: WGS84 latitude/longitude in degrees, NCN/NOTA membership and
activity evidence) and ``scripts/screen_gnss_sites.py`` (per-site GNSS-IR
screening: signal, antenna, antenna height, sampling interval on sampled UTC
days). Each config station becomes one ``kind='gnss'`` map feature whose
``gnss_ir_screening`` is the screen's overall result (``pass``, ``fail``,
``error``) or ``not screened``. Screening covers equipment and geometry only;
ground surface, vegetation and frozen ground are not assessed.
"""

NCN_SITE_LOG = 'https://noaa-cors-pds.s3.amazonaws.com/station_log/{site}.log.txt'
CHECK_LABELS = {'signal': 'L2C signal', 'antenna': 'Antenna', 'antenna_height': 'Antenna height',
                'sampling_interval': 'Sampling interval'}


def _equipment(result):
    """Receiver and antenna/radome from the latest screened day with a RINEX header."""
    days = [d for _, d in sorted(result.get('days', {}).items()) if d.get('source')]
    if not days:
        return []
    last = days[-1]
    return [['Receiver', last.get('receiver')], ['Antenna / radome', f"{last.get('antenna')} / {last.get('radome')}"]]


def gnss_features(config, screening=None):
    """Map features (WGS84 degrees) for every config station, annotated with its screening outcome."""
    results = {s['id']: s for s in (screening or {}).get('stations', [])}
    days = (screening or {}).get('sampled_days_utc', [])
    sources = [[s['name'], s['url']] for s in config.get('sources', []) if s['url'].startswith('https://')
               and '<site>' not in s['url']]
    features = []
    for station in config['stations']:
        result = results.get(station['id'])
        outcome = result['overall'] if result else 'not screened'
        rows = [['Networks', ' + '.join(station['networks'])], ['GNSS-IR screening', outcome]]
        if result and 'checks' in result:
            rows += [[CHECK_LABELS.get(name, name), f"{check['status']}: {check['reason']}"]
                     for name, check in result['checks'].items()]
            rows += _equipment(result)
            rows.append(['Screened days (UTC)', f"{len(days)} days, {days[0]} to {days[-1]}"])
        elif result:
            rows.append(['Screening error', result.get('error')])
        links = list(sources)
        if 'NCN' in station['networks']:
            links.insert(0, ['NCN site log', NCN_SITE_LOG.format(site=station['id'].lower())])
        features.append(dict(
            id=station['id'], name=station.get('name') or station['id'], kind='gnss',
            latitude=float(station['latitude_deg']), longitude=float(station['longitude_deg']),
            rows=rows, links=links, gnss_ir_screening=outcome,
            activity=dict(status='active', basis='; '.join(station.get('activity_evidence', [])),
                          as_of_utc=config.get('window', {}).get('end'))))
    return features
