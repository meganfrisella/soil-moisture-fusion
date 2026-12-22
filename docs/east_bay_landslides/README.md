# East Bay landslides

Exploration of the ten East Bay Hills focus catchments of Thomas et al. (2019, WRR,
doi:10.1029/2019WR025577) as an evaluation domain for a fused soil-moisture product
(in-situ probes + GNSS-IR + satellite products including NISAR).

Run from the repository root:

    pixi run python scripts/east_bay_build_maps.py

Tests: `pixi run python -m unittest tests/test_east_bay.py`.

- `east_bay_build_maps.py`: the command-line entry point. It fetches the catchments and the site catalogs, keeps sites within 5 km of the catchments, and writes `catchments.geojson`, `sites.csv`, `sources.json`, `east_bay_sites_map.png`, `east_bay_probes_map.png` (the same map without GNSS sites) and `east_bay_nisar_grid_map.png` to `--output-dir` (default `outputs/east_bay_landslides`). With `--candidates gnss_ir/east_bay_landslides_candidates_stations.json`, the map shows only the current GNSS sites that pass the GNSS-IR screen (labelled "Current GNSS site"; historical GNSS sites are never drawn), and `sites.csv`, which keeps every site, gains a `gnss_ir_screening` column.
- `catchments.py`: catchment polygons from USGS ScienceBase `EastBayBound-UTM.zip` (doi:10.5066/P98MVEGI; NAD83 / UTM 10N), MD5-verified, and the buffered study region.
- `sensors.py`: probe and GNSS catalogs, merged into one site table with record spans and current/historical/unknown status.
- `nisar_grid.py`: NISAR SME2 200 m EASE-Grid 2.0 cell edges and per-catchment cell counts.
- `figures.py`: shared map and time-series style (colours, land context, frame, scale bar, PST axis); each script draws its own figure.
- `east_bay_balt_network_map.py` and `wbd.py`: the BALT-network probe map, with WBD HUC-12 outlines. It writes `balt_network_probes_map.png`, `balt_network_probes.csv` and `balt_network_sources.json`; see the section below.
- `east_bay_gnss_ir_config.py`: GNSS-IR screening inputs (current GNSS sites and NISAR SME2 dates over the catchments). With `--screening`, it writes the candidate config from a finished screen.
- `east_bay_wy2026_figure.py` and `nisar_cell.py`: WY2026 soil moisture at GNSS site P223. It plots SMAP L4 root-zone and surface, GNSS-IR and NISAR SME2 volumetric water content, and daily rain, and writes `wy2026_P223_soil_moisture.png`, `wy2026_P223_series.csv` and `wy2026_P223_summary.json`. See the WY2026 section below.
- `east_bay_saturation_figure.py` and `soil_saturation.py`: Thomas Fig. 6a for WY2017, plus daily GNSS-IR and BALT1 rain series. They write `thomas_fig6a_wy2017.png`, `soil_saturation_3hr.csv`, `gnss_vwc_daily.csv`, `balt1_rain_daily_wy2017.csv` and `saturation_summary.json`; see the section below.

## Catalog coverage and limits

- **Probes searched:**
  - ISMN (including SoilSCAPE and COSMOS)
  - USGS BALT landslide-monitoring sites (doi:10.5066/P13T8KQH)
  - NRCS AWDB (any network with an SMS element)
  - NOAA USCRN
  - AmeriFlux (towers listing SWC)
  - USGS Water Data parameters 74207 and 46311

  Only USGS BALT1, in the San Leandro (SL) catchment, falls within the region. Its status is `unknown`: the public release covers only 2022-12-25 to 2023-01-19 (PST). The record Thomas et al. used (WY2016–2017) is in doi:10.5066/F7M0449D.
- **Probes not searched:**
  - CIMIS: the standard sensor suite has soil temperature but no soil moisture, and the public station API returned HTTP 404.
  - NOAA PSL / California DWR soil-moisture stations: no machine-readable inventory was found.
  - Private networks: not searched.
- **GNSS:** the site list is the union of NOAA NCN, EarthScope GAGE (all networks) and the Nevada Geodetic Laboratory holdings.
  - `rinex_catalog = NGL only` marks sites, such as BARD, Caltrans and LBNL, whose RINEX are not in the NCN/EarthScope archives that the repository's downloaders read.
  - `sites.csv` does not assess GNSS-IR suitability; see the screening section below.
- **Status:** a site is `current` if its record ends within 365 days of `--as-of`, or if NCN lists it "Operational".
- **NISAR grid:** the grid map shows cell geometry only. It says nothing about SME2 acquisition coverage or retrieval quality over the catchments.

## BALT network and nearby soil-moisture probes (2026-12-02)

`east_bay_balt_network_map.py` maps soil-moisture probes over the box around BALT1–4 and the Thomas catchments, padded 10 km; the catchments set the area but are not drawn (EPSG:26910; about 37.45–38.15° N, 122.69–121.76° W). Probes are in-ground point sensors and cosmic-ray (COSMOS) stations of any status; GNSS-IR is excluded.
- **Background:** USGS Watershed Boundary Dataset HUC-12 subwatershed outlines (`wbd.py`; The National Map WBD service, cached under `data/wbd/`), the map's only boundary layer. The 78 units in the area were loaded to WBD on 2024-08-15. They do not follow the Thomas catchments (compared on an earlier version of this map), which are the hand-drawn ("producer defined") mapping areas of the Corbett & Collins (2023) landslide inventory (doi:10.5066/P98MVEGI), not a hydrologic database.
- **Catalogs** (queried each run, as in `east_bay_build_maps.py`): ISMN, the BALT data release (BALT1–3), NRCS AWDB, USCRN, AmeriFlux and USGS Water Data (now including parameter 72181, volumetric fraction).
- **Manual search** (`metadata/soil_moisture_probes/bay_area_probes.csv`, with every source checked in `sources_searched.md`):
  - USGS BALT4 near Pacifica, from the USGS page's map GeoJSON (~100 m). Its numeric data are not public; only the real-time plots are.
  - NOAA PSL HMT-West Clayton (`cyn`), 10 and 15 cm since 2014, public.
  - Research sites with no published coordinates or public data, placed from place names (±1–3 km, marked * on the map): the LBNL Berkeley Hills landslide network and three UC Davis / MMWD sudden-oak-death plot areas on Mt. Tamalpais.
- **Status:** BALT1–4 are current: their USGS real-time soil-moisture plots were last modified 2026-12-02 (checked by HTTP HEAD each run). Of the others, Clayton is current, Sherman Island (AmeriFlux US-Snd, also in ISMN) is historical, and Concord Grazed Grassland (AmeriFlux US-CGG) and the research sites are unknown.
- **Nothing found** in CDEC, CIMIS (soil temperature only), NEON, SoilSCAPE, COSMOS/CRNS, CUAHSI HIS, HydroShare or the other networks listed in `sources_searched.md`. Synoptic/MesoWest needs a token and was not searched.

## GNSS-IR screening (2026-12-01)

The 15 current GNSS sites were run through `scripts/screen_gnss_sites.py` on the 79 UTC dates of NISAR SME2 acquisitions intersecting the catchments (2025-11-01 to 2026-10-21). Results are in `gnss_ir/east_bay_landslides_screening.json`.

How the screen decides:
- **Per-day signal check, judged on data:** a day passes on L2C with at least 10 gnssir-accepted L2C arcs (gnssrefl's `minvalperday` default). Otherwise it can pass on the L1 C/A fallback with at least 10 accepted L1 arcs.
- **Sampling:** each day must have an interval of at most 15 s, or a per-arc Nyquist reflector-height limit of at least 8 m (as in gnssrefl `max_resolve_RH`).
- **Site rule:** a site passes when at least one day passes. Its median reflector height (RH), from those days' arcs, must lie within 1–3 m ± 0.05 m.
- **Flagged, not failed:**
  - alternate antennas
  - use of the L1 fallback
  - RH accepted only by the tolerance
  - passing on only some days
  - RINEX 2 L2 anti-spoofing loss-of-lock flags (P(Y)-like)

`gnss_ir/east_bay_landslides_candidates_stations.json` lists every passing site plus OHLN (kept by request), each with its flags.

- **Pass on L2C (5):** P223 (LC), P224 (SP), P225 (DC), P229 (PR, 72 of 79 days) and P262 (0.02 km outside, 72 of 74 days). Median RH is 1.1–1.9 m.
- **Pass on L2C with flags:**
  - ZOA1 (4.7 km outside): 66 of 66 days. Its L2 carries the anti-spoofing flag on every day, yet it yields about 34 accepted L2C arcs per day. Non-choke-ring antenna (MPL_WAAS_2225NW).
  - ROCP (SR): L2C on 60 days and L1 on its 16 P(Y)-like days.
  - P181 (BK): L2C on 40 days and L1 on 39. Its 30 s NCN days have about 10 L2C arcs per day.
- **Pass on L1 only (BARD Septentrio sites; P(Y)-like L2 on every day):**
  - BRI2 (SP): 79 days, about 19 L1 arcs per day, RH 1.21 m with interquartile range (IQR) 1.14–1.36 m.
  - EBMD (1.6 km outside): 79 days, RH 1.94 m. The IQR of 1.84–5.26 m points to a second reflector; consider azimuth masking.
  - SRB2 (BK): only 7 of 79 days.
- **Kept but failing the screen:** OHLN (HC). It passes on L1 on 75 days, but its L1 median RH of 0.91 m is below the 0.95 m limit.
- **No data:** CACN, CAPL and CAFN have no RINEX in NCN, EarthScope or SOPAC.

## Thomas Fig. 6a with GNSS-IR (WY2017)

`east_bay_saturation_figure.py` redraws Thomas et al. (2019) Fig. 6a for 2016-10-01 to 2017-09-30 (PST, UTC−8) as a single panel. It also writes daily GNSS-IR soil moisture (`gnss_vwc_daily.csv`) and BALT1 rain (`balt1_rain_daily_wy2017.csv`), which are not plotted. Its units and methods are documented in `soil_saturation.py`.

- **Ground (BALT1):** Thomas cite doi:10.5066/F7M0449D, which publishes the four sensors they averaged (upslope 0.25/0.70 m, downslope 0.30/1.40 m) for **2016-11-01 to 2017-03-31 only**.
  - October 2016 and April–September 2017 are not in any public ScienceBase release, so the figure marks them as unpublished.
  - The same release's 2010–2016 file is a different 12-sensor array (0.2–0.8 m) and ends 2016-09-22.
  - Thomas give porosities of 0.43 and 0.34 without saying which array each belongs to. Upslope 0.43 / downslope 0.34 best matches the published curve; the other assignment differs by at most about 1 percentage point.
- **Satellite:** SMAP L4 SPL4SMGP v008 `sm_rootzone_wetness` (0–100 cm water content as a fraction of the model's porosity), staged with gaia-cli.
  - It is averaged over the 9 km cells touching the SL catchment, weighted by each cell's area inside SL, like Thomas's Thiessen weighting.
  - Thomas used an earlier L4_SM version, so the curve need not match theirs exactly.
- **Rain (CSV only):** BALT1's on-site tipping-bucket gauge, from the same release (`BALT1-nov2016-mar2017-rainfall.csv`). The 10-minute totals are summed into PST days; the gauge is published for Nov 2016 – Mar 2017 only.
  - The value 99999 is a missing-value code; the metadata doesn't name it.
  - 11 days are incomplete (`n_values` < 144); 2016-11-30 to 2016-12-02 have no data.
- **Colors and shading:** lines follow Thomas Fig. 6a (ground black, satellite grey). The landslide season and windows are not shaded. The four windows, digitized from Fig. 6a's dark red bars (±0.5 day; the paper gives no dates), are recorded in `saturation_summary.json`.
- **GNSS series (CSV only): PBO H2O at P226 (default `--gnss-source pbo_h2o`).** P226 (south San Jose, 52.1 km from BALT1) is the nearest GNSS site with a published PBO H2O record in WY2017. Its values are used as is: L2C, vegetation-corrected, leveled by PBO H2O to STATSGO residual soil moisture, in m³/m³. No re-leveling or saturation conversion is applied yet.
  - It has 212 WY2017 days, but none from 2016-12-30 to 2017-05-16, which covers the whole landslide season. PBO H2O reports no sigma for these days.
  - Daily r with SMAP L4 is 0.73 over those 212 days; with BALT1 it is 0.31, on only n = 40 days (Nov–Dec).
  - The nearer PBO sites (P223, P229, P222, P262, P248, P181, P227) have PBO H2O files with no soil-moisture rows. P225, P224, P230 and P178 have no file. P228 (38.5 km) ends 2016-10-05.
- **GNSS site choice (WY2017 screen):** `east_bay_gnss_ir_config.py --study-period` lists the 22 GNSS sites whose record spans WY2017. `scripts/screen_gnss_sites.py` then screened them on the 15th of each month (results in `gnss_ir/east_bay_landslides_wy2017_screening.json`).
  - **ZOA2** is the nearest site that passes on L2C (`--gnss-source gnssrefl`, the default site there): 24.8 km from BALT1, 4.7 km outside the catchments. Its median is 28.5 L2C arcs/day passing QC, on 12 of 12 days, with a median RH of 1.76 m. It is flagged for a non-choke-ring antenna (MPL_WAAS_2225NW).
  - ZOA2's gnssrefl L2C series (456 of 460 days) does not behave like soil moisture. It is anti-correlated with BALT1 (daily r = −0.63, n = 144, Nov–Mar), falls to about 0.06 m³/m³ in the wettest months (Jan–Feb), and shows no storm peaks. The WAAS antenna may be seeing a roof or pavement rather than soil; the screen cannot detect that.
  - ZOA1, on the same FAA WAAS monument, also passes on L2C, with a median of 21.5 L2C arcs/day.
  - Every closer site fails on L2C:
    - P223, P225, P229 and P224 record only P(Y) L2 (0 L2C arcs pass) and pass only on L1.
    - ROCP and SCCP have no SNR observables in their SOPAC files.
    - CAPL has no RINEX.
  - Among the BARD/LBNL sites, LRA4 is at most L1-only (median 5 L2C arcs). LRA1–3 pass on neither signal. LRA5 and LRA6 have no files.
- **GNSS-IR with gnssrefl at P223/P225 (`--gnss-source gnssrefl --sites P223 P225 --signal l1`):** phase-based daily VWC (m³/m³, ~0–5 cm) on **L1 C/A**, run with defaults on UTC days 2016-06-28 to 2017-09-30 so that 2016 also has a leveling window (DOY 180–273). Values assume the driest 15 % of leveling-window days equal 0.05 m³/m³.
  - Why L1: in WY2017, P223 (EarthScope) and P225 (NCN) RINEX 2 carry only semi-codeless P(Y) L2 (S2 with the anti-spoofing flag on every observation). gnssir finds about 60 L2C arcs a day, but at most 2 pass its QC, against about 56 (P223) and 26 (P225) L1 arcs a day.
  - gnssrefl converts phase to VWC with the L2C bare-soil slope (1.48 %VWC per degree, Small et al. 2016), so the L1 values apply that calibration unvalidated.
  - Result: the L1 series does not behave like soil moisture.
    - P223 (398 days with VWC) is anti-correlated with BALT1 (daily r = −0.72, n = 137 UTC days, 2016-11-01 to 2017-03-31): it is about 0.35 m³/m³ in Oct–Dec and about 0.23 m³/m³ in the wettest months, Jan–Feb. SMAP L4 vs BALT1 on the same days gives r = 0.90.
    - P225 (210 days) is sparse and uncorrelated (r = 0.16, n = 55).
    - Neither site has VWC for most of April–May 2017.
    - Treat these values as unreliable. One possible cause is winter growth of annual grass affecting L1 phase, but it has not been tested.
  - ROCP's 2017 SOPAC RINEX has no SNR observables (C1 L1 L2 P1 P2 only), so it has no GNSS-IR values for WY2017.
  - P223's PBO H2O file (EarthScope) has no soil-moisture rows, and P225 has none.

## WY2026 at GNSS site P223

`east_bay_wy2026_figure.py` covers 2025-10-01 to 2026-09-30 (PST). It has no BALT1 series: no WY2026 record is published. The figure is centred on P223, the nearest current GNSS site to BALT1 (4.9 km, inside LC) that passes the 2026 GNSS-IR screen on L2C (79 of 79 NISAR-date days, median 47 accepted L2C arcs/day, no flags).
- **Top panel (volumetric water content, m³/m³):**
  - SMAP L4 `sm_rootzone` (0–100 cm) and `sm_surface` (0–5 cm) at the 9 km cell containing P223.
  - GNSS-IR daily L2C water content (~0–5 cm) with gnssrefl's default leveling (driest 15 % of DOY 180–273 days = 0.05 m³/m³).
  - NISAR SME2 `soilMoisture` at the nearest 200 m cell where more than half of the WY2026 acquisitions are recommended (`nisar_cell.py`, searched within ±5 km). Only that cell's recommended acquisitions are shown, as a line.
  - Uncertainty is not drawn; the series CSV keeps GNSS-IR's standard error and NISAR's `soilMoistureUncertainty`.
  - Each legend entry gives that series' WY2026 Pearson r with SMAP L4 root zone, on daily means matched by UTC day.
- **Why not P223's own NISAR cell:** all 75 WY2026 acquisitions there are "not recommended".
  - The cell is tree cover beside Lake Chabot, with a water-body fraction of 0.18.
  - Its `surfaceQualityFlag` sets bit 0 (static water body) and bit 8. The Rev C spec does not define bit 8, but across the East Bay it is set on 100 % of tree-cover cells and on 0–4 % of other land covers. DSG is always not recommended where bit 8 is set.
  - PMI and TSR carry the HV backscatter anomaly (candidate bit 5), which TSR sets on 100 % of East Bay cells.
  - Across the East Bay box, 62–74 % of valid cells are not recommended on any acquisition.
- **Bottom panel (rain):** GHCN-Daily US1CAAL0043 (CoCoRaHS "Castro Valley 1.7 WNW", 1.0 km from P223), in daily mm.
  - Each value covers the 24 hours ending about 07:00 local time on its date.
  - Multiday totals (MDPR) are left out.
  - BALT1's WY2026 rain exists only as a live two-week PNG plot, so it can't be used.
- SMAP and NISAR are read through gaia-cli.
- The summary JSON reports daily correlations of GNSS-IR with SMAP surface and with NISAR, as a reliability check on the site.
