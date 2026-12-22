# Sources searched: Bay Area in-situ soil-moisture sites (BALT network map)

- **Box:** WGS84, latitude 37.45 to 38.15 N, longitude -122.69 to -121.76.
- **Searched on:** 2026-12-02.
- **Results:** in-box sites are in `bay_area_probes.csv` (read by `scripts/east_bay_balt_network_map.py`). The one-off search scripts and raw responses were not retained; the queries are given below.
- **Assisted:** the search was run by Claude Code (AI) agents and spot-checked; null results were not all re-verified.
- **Excluded by design:** GNSS-IR, satellite and model products, fuel-moisture sticks, and grab-sample-only campaigns.

## USGS Landslide Hazards Program

| Source | URL / query | Outcome |
|---|---|---|
| BALT4 science page | https://www.usgs.gov/natural-hazards/landslide-hazards/science/san-francisco-bay-area-sf-peninsula-balt4-site-near | **Found BALT4.** The page text has no coordinates. It says the site is Active, installed winter 2012, and has two nests of VWC sensors plus piezometers. |
| BALT4 "Study Area" map GeoJSON | `/sidebar-map/node/48099` → https://d9-wret.s3.us-west-2.amazonaws.com/assets/palladium/production/s3fs-public/geodata/node-48099.geojson | **BALT4 = 37.577, -122.447.** The BALT1/2/3 study-area GeoJSONs (nodes 45784, 48097, 48098) agree with the data-release coordinates to 34–91 m. |
| BALT4 real-time page | https://www.usgs.gov/programs/landslide-hazards/science/san-francisco-bay-area-pacifica-ca-balt4-landslide-monitoring | Shows PNG plots only. On 2026-12-02 they read "last recorded data value 12/02 09:55 PST". Upper nest: VWC at 20 and 62 cm, piezometer at 77 cm. Lower nest: VWC at 20 and 57 cm, piezometer at 90 cm. |
| Landslide Monitoring Stations / "current monitoring stations" | https://www.usgs.gov/programs/landslide-hazards/science/landslide-monitoring-stations, with map GeoJSON node-43931.geojson | The map has 30 points. Only BALT1–4 fall in the box. US-50, the Dixie Fire sites and the southern California post-fire sites are all outside it. No BALT5 or later. |
| Real-time plot store | `https://landslides.usgs.gov/static/landslides-realtime/plots/balt{1..6}_ppVWC{us,ds}_twoWeek.png` | balt1–4 return HTTP 200, updated 2026-12-02. balt5 and balt6 return 403 (do not exist). BALT1, 2 and 3 are also current. |
| Rainfall and Landslides in Northern California | https://www.usgs.gov/programs/landslide-hazards/science/rainfall-and-landslides-northern-california | The "current soil moisture conditions" links for East Bay, Marin, San Francisco and San Mateo go to the BALT1, BALT2, BALT3 and BALT4 pages. No other sites. |
| Collins et al. 2012, 11th Int. Symp. Landslides | archived PDF: `web.archive.org/web/2013id_/http://landslides.usgs.gov/docs/collins/Collins_et_al_-_Monitoring_shallow_landslides_in_SFB_California.pdf` | Four sites installed May 2009: East Bay, Marin, and SF Peninsula #1 and #2 (both in San Mateo County). EC-5 VWC sensors at about 20 and 80 cm, sometimes with a middle sensor, plus Stevens pore-pressure sensors. These four are BALT1–4; no other historical sites. |
| Collins et al. 2026, Landslides | doi:10.1007/s10346-026-02788-9 (pubs id 70277694) | Abstract only (paywalled). Uses the BALT data-release sites. |
| EGU24-7260 (Collins, Corbett, Brien) | reviewed by the literature subagent | Mentions only the four BALT stations. |

## USGS ScienceBase / data.usgs.gov / Water Data

| Source | URL / query | Outcome |
|---|---|---|
| ScienceBase spatial + keyword search | `scripts/sciencebase_search.py`: `catalog/items?q=<term>&filter=spatialQuery={wkt:box,relation:intersects}`. Terms: soil moisture, volumetric water content, soil water content, BALT, landslide monitoring, TDR, piezometer, cosmic-ray neutron, hillslope hydrology, soil water, tensiometer, vadose zone | Only in-situ hits are 66ccb50cd34e98e8a92435bf (doi:10.5066/P13T8KQH, BALT1–3, already covered) and 597f50bbe4b0a38ca2774b95 (doi:10.5066/F7M0449D, Thomas et al. 2017, BALT1 again). Everything else is a model or grid product (BCM, Cal-Adapt, NLDAS, ...). |
| ScienceBase text search | `scripts/sciencebase_text.py`: BALT4, Pacifica landslide, Marin/San Mateo/Oakland/Berkeley/Mt Diablo terms | None new. |
| USGS Water Data parameter-code gap check | `scripts/usgs_soil_parameter_gap.py`: every parameter code whose name mentions soil moisture or water content (46311, 72181, 74207, 99232), then `time-series-metadata` with the box bbox | Zero series in the box. Parameter code 72181 (volumetric fraction) was then added to `sensors.py`. |
| USGS CA Water Science Center soil-moisture projects | usgs.gov pages (Pepperwood, Feather River, Yosemite) | All outside the box. |
| USGS NGWOS cosmic-ray stations | usgs.gov NGWOS page | Colorado basin only. None in the box. |

## Agencies and networks

| Source | URL / query | Outcome |
|---|---|---|
| CA DWR CDEC | Sensor list https://cdec.water.ca.gov/reportapp/javareports?name=SensList gives soil-moisture sensors 122, 197–199, 242–244, 282–288, 309, 310, 315, 317–319. `scripts/cdec_soil_moisture.py` runs a statewide `dynamicapp/staSearch?sensor_chk=on&sensor=<n>` for each sensor and filters to the box. | 138 soil-moisture stations statewide, **none in the box**. The nearest is SH4 (St. Helena), about 83 km away. The RAWS stations in the box that are in CDEC (ONO, OSO, LTR, BNE, BKD) carry fuel moisture only, so they are excluded. |
| Synoptic Data / MesoWest | `https://api.synopticdata.com/v2/stations/metadata?bbox=...&vars=soil_moisture` | **Token required** (HTTP 401 "Missing token"), and no public listing was found. **Not searched.** The main California providers that flow into Synoptic (RAWS via CDEC, NOAA HMT/PSL, CW3E) were checked directly instead. |
| NOAA MADIS public surface CGI | `madisXmlPublicDir?...&nvars=SOILM` with the box | Returned "No matching data found" (and the same statewide). Public MADIS excludes restricted mesonets, so this is inconclusive. |
| NOAA PSL / HMT-West | Site inventory https://psl.noaa.gov/data/obs/sites/ (State=CA). `scripts/psl_site_check.py` checks the site-details pages of all 19 CA sites in the box. | **Found cyn (Clayton):** soil moisture at 10 and 15 cm since 2014-09-24, still active. The other 18 in-box sites have no soil-moisture instruments, active or removed: ccr, lvr, rmd, zoa, mck, svc, cdt, fse, mvt, nct, npj, tbn, oda, mds, mdn, snl, flc, mts. |
| NOAA NWS / CNRFC | Web search plus cnrfc.noaa.gov | No CNRFC soil-moisture observation network of its own was found. CNRFC uses the HMT/DWR stations (covered above). |
| CW3E (Scripps) | cw3e.ucsd.edu/metadata/sites (checked by the literature subagent) | No sites in the box. The nearest is Bodega Bay. |
| COSMOS-US / CRNS | Zreda et al. 2012 HESS site table, the COSMOS map (server did not connect) and web searches | No CRNS in the box. The California COSMOS sites are Tonzi, Soaproot, P301 and the UC Irvine sites. |
| SoilSCAPE | NASA CMR `collections.json?keyword=SoilSCAPE` | Collection extents rule out the box: SoilSCAPE_1339 has west limit -120.99, and SoilSCAPE_V2_2049 has north limit 37.20. None in the box. |
| NEON | https://data.neonscience.org/api/v0/sites | Nearest sites are SJER and SOAP (Sierra foothills). None in the box. |
| LTER / CZO / CZNet | Network site lists | None in the Bay Area. The Eel River CZO (Angelo) is about 200 km north. |
| UC Natural Reserve System | Reserve list | No reserve in the box. Blue Oak Ranch (about 37.38 N, -121.74) and Jepson Prairie (about 38.27 N) are outside it. |
| Stanford / UC Berkeley / UCSC sites | Literature subagent plus web searches | Jasper Ridge (about 37.40 N) is outside the box. UCSC is outside. UC Berkeley campus lands (Russell, Tilden/Strawberry Canyon, Richmond Field Station, Gill/Oxford tracts): no installed soil-moisture sensors found. The one Berkeley-area find is the LBNL site, listed separately below. |
| East Bay Regional Parks | https://ebparks.org/public-safety/fire/weather-station-raws | Ten RAWS (fuel moisture/weather only; CDEC metadata confirms no soil sensors). No soil-moisture monitoring found. |
| Midpeninsula Open Space / SFPUC / MMWD | Web searches and literature | Midpen and SFPUC: none found. MMWD: **found** the UC Davis sudden-oak-death restoration plots on Mt. Tamalpais (Cobb et al. 2017, PSW-GTR-258), about 2015–2017, data not public. |
| Caltrans geotechnical (Devil's Slide and others) | Web and literature searches | No soil-moisture instrumentation found (inclinometers and piezometers only). |
| CUAHSI HIS Central | `GetSeriesCatalogForBox2` with the box, conceptKeyword "Soil moisture", "Volumetric water content", "Soil water content", "Soil temperature" | No soil series. The only hits are CoCoRaHS snow water equivalent. |
| HydroShare | `scripts/hydroshare_search.py`: hsapi `full_text_search` (its spatial filter is disabled), with box/point coverage tested locally | 394 resources scanned, none in the box. |
| SMAP Cal/Val core and sparse sites | NSIDC-0712 and SMAP core-site lists | No core site in the Bay Area. The sparse networks are SCAN/USCRN/etc., already covered. |
| NASMD (Texas A&M) | http://soilmoisture.tamu.edu/ | Site is down (load-balancer default page). Its constituent networks (SCAN, SNOTEL, USCRN, AmeriFlux, ...) are covered by ISMN, AWDB, USCRN and AmeriFlux. |
| CIMIS | CIMIS Web API data items, taken from the cimir R package's item table (`sysdata.rda`) | **No soil moisture.** Items are hly-soil-tmp and day-soil-tmp-* (soil temperature) plus weather and ETo. |
| PG&E weather stations | PG&E fact sheet and web searches | Wind, temperature and humidity (fuel moisture is a separate input). No soil moisture. |
| Citizen science | GLOBE API (current endpoint not found; GLOBE soil moisture is mostly gravimetric grab sampling, which is excluded); Earthwatch bioswale study (Meixner et al. 2021, doi:10.3390/su132212520) | The GLOBE API path could not be found (HTTP 400/404). Earthwatch: Vegetronix "GIBox" sensors were used in bioswales in several cities, but **no San Francisco site, location or data is reported** (data on request), so it is not listed. Personal weather stations with soil probes (Davis/WeatherLink, Weather Underground) cannot be listed without an API key. |
| ISMN (gap check only) | Cached `data/ismn/2026-12-01/network_station_details.json` | None in the box. US-Snd (Sherman Island, 38.0373, -121.7537) is about 0.6 km east of the box edge. |

## Literature (installed sensors)

These were reviewed by the literature subagent and spot-checked. Search terms covered Thomas, Collins, Corbett, Baum, Godt, Smith, Stock, Reid, Schmidt, Mirus, Lu, Johnson & Sitar, Montgomery & Dietrich, Oakland/Berkeley hills, Marin, San Mateo coast and Mt. Diablo.

| Item | Outcome |
|---|---|
| LBNL Berkeley Hills urban landslide: EGU23-8179; ITINERIS training slides; Fiolleau et al. 2023, doi:10.1016/j.jappgeo.2023.105090 | **Found, in the box.** Wireless soil-moisture/suction network: 18 sensors, first deployed Oct 2019, operational since Feb 2022. No coordinates and no public data. |
| Cobb et al. 2017, PSW-GTR-258, Mt. Tamalpais SOD plots | **Found, in the box (estimated).** 2 sensors per plot at 30 cm and 70–100 cm, across 30 plots. |
| Thomas et al. 2017/2018/2019 | BALT1 only (already covered). |
| Johnson & Sitar 1990 (Can. Geotech. J.) | Tensiometers and piezometers only; site not located. Excluded. |
| Montgomery & Dietrich 1995 (Marin hollow) | Piezometers and discharge only. Excluded. |
| Mission Peak landslide (Fremont) | Inclinometers and piezometers only. Excluded. |
| Arena 2025 thesis (Marin Headlands) | Handheld TDR spot readings only. Excluded. |
| Cohen-Waeber 2018 thesis (Berkeley Hills) | GPS, InSAR and wells only. Excluded. |
| Ryals & Silver 2013 (Nicasio, CS616 probes, 2009–2013) | 38.06, -122.71. **Outside the box** (about 1.8 km west). |
| LBNL Point Reyes hillslope, ESS-DIVE doi:10.15485/2483569 (TEROS 12 at 10, 30, 60 and 90 cm, 2021–2024, public) | 37.971, -122.732. **Outside the box** (about 3.6 km west). |
| ESS-DIVE keyword search (landslide Berkeley, Berkeley hills soil moisture, urban landslide) | No Bay Area soil-moisture package found. |
