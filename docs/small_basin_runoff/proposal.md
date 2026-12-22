# Soil Moisture Fusion for Small-Basin Storm Runoff: Proposal

Nov 12, 2026 · Megan

## Setup

**Question.** Can relationships learned at ground soil moisture sensors be transferred to small basins that have no sensors, and does that improve storm runoff prediction there?

**Hypothesis.** In small basins without nearby sensors, pre-storm soil moisture from a fused product predicts event runoff coefficient and peak flow better than SMAP L4 plus antecedent rainfall. The gain shrinks as a basin gets farther from, or less similar to, the training sensors.

The hypothesis is only claimed under these assumptions:

| Assumption | How the study enforces it |
| --- | --- |
| Antecedent wetness controls runoff (saturation excess) | Basins with aridity index (P/PET) above ~0.4; wet-season storms only |
| Satellites can see the soil | Low-to-moderate vegetation (vegetation water content < 5 kg/m²); no snow or frozen-ground events |
| Surface moisture tracks deeper storage | Wet season only; checked against multi-depth probes |
| Sensor-site relationships transfer | Target basins lie inside the training range of terrain, soil, climate and land cover |
| Event rainfall is well measured | Radar-based rainfall; events dropped where rainfall products disagree |
| Streamflow reflects natural runoff | Unregulated basins under 200 km² |

**Study region and dates.** The study covers the conterminous US (CONUS). Computation is limited to sensor sites and the footprints of gaged basins that pass the filters above, not wall-to-wall grids.

- **Phase 1:** April 2015 to September 2025 (SMAP era). Each basin's wet season is set from its own rainfall climatology. Sentinel-1 supplies the fine-scale pattern.
- **Phase 2:** June 2026 onward, adding NISAR. Calibrated NISAR data begin 17 June 2026.

## Approach

Start with a statistical/ML baseline and add physics only if it leaves structured errors. The work has two steps: Step A estimates daily pre-storm soil moisture for each basin, and Step B predicts runoff from it.

**Modeling techniques.**

| Stage | Step A: soil moisture | Step B: runoff |
| --- | --- | --- |
| 1. Statistical / ML (first) | Gradient-boosted trees, then an LSTM, trained to predict daily probe soil moisture (surface and profile mean) from the inputs below. Conditional merging as the simplest fusion. Bayesian spatiotemporal latent field as the full version, with point-to-grid support, source bias terms and posterior uncertainty. | Rank correlation of pre-storm soil moisture with runoff coefficient. Gradient boosting on event rainfall plus pre-storm soil moisture, for runoff coefficient and peak. |
| 2. Physical + statistical (later) | A land model (SMAP L4, WLDAS or National Water Model) as the prior mean, with a learned correction. A water-balance bucket for depth. Equation discovery (PySINDy, Spline-SR) for drydown and surface-to-depth dynamics. | Fused soil moisture as the initial condition of an event model, or assimilated into a distributed model such as GAIA's `hydrostate`. |

**Input datasets.**

| Dataset | Role | Coverage |
| --- | --- | --- |
| SMAP L3 enhanced | Coarse temporal backbone | 9 km, every 2–3 days, 2015 on |
| Sentinel-1 backscatter, then NISAR HH/HV backscatter | Fine spatial pattern | Sentinel-1 2015 on, sparser after 2021; NISAR aggregated to 90 m, June 2026 on |
| In-situ probes (USCRN, SCAN, Oklahoma Mesonet, TxSON) | Training target; the only depth information | Points, daily, multi-depth |
| GNSS-IR soil moisture, derived with `gnssrefl` from NOTA and CORS stations | Extra daily surface sites | Points, daily |
| Radar-based rainfall and potential evapotranspiration | Dynamic predictors; event rainfall | Gridded, hourly to daily |
| Terrain wetness index, soil texture, land cover, vegetation, aridity | Guide transfer between sites | Static grids |

**Ground-truth labels.**

- **Step A:** probe soil moisture at held-out sensors.
- **Step B:** event runoff coefficient (quickflow ÷ event rainfall) and event peak flow, from USGS 15-minute discharge at basins under 200 km². Basins come from GAGES-II and CAMELSH; event rules follow Crow et al. (2018).
- **Smallest scales:** nested research watersheds supply a test below 9 km².

## Evaluation

The test is whether the fused product adds runoff skill over SMAP L4 plus antecedent rainfall in basins whose nearby sensors were withheld from training.

**Baselines.**

| Family | Product | Role |
| --- | --- | --- |
| Null | Antecedent precipitation index | If soil moisture cannot beat this, it adds nothing |
| Satellite retrieval | SMAP L3 enhanced (9 km) | Coarse reference |
| Downscaled or merged satellite | NSIDC-0779 (1 km, to June 2024); SMAP-HydroBlocks (30 m, 2015–2019); SMAP/Sentinel-1 (1–3 km) | Fine-scale comparators over limited periods |
| Land model | WLDAS (~1 km, western US); National Water Model retrospective (to January 2023) | Model-driven soil moisture at fine scale |
| Satellite + land model | SMAP L4 (9 km) | **Primary baseline** |
| Sensor only | Nearest probe or GNSS-IR site; conditional merging | Shows whether fusion beats copying a neighbor |

**Dataset splits.** Hold out space, not only time, because the claim is about transfer to places without sensors.

| Split | How it is drawn | What it tests |
| --- | --- | --- |
| Leave-sensor-out, spatially blocked | Sensors grouped into blocks wider than the soil moisture correlation length (tens of km); whole blocks withheld | Step A: transfer of soil moisture to new sites |
| Leave-basin-out with a sensor exclusion buffer | For each test basin, every sensor within 0, 10, 25 and 50 km is removed from training | Step B: runoff skill without nearby sensors; gives the skill-versus-distance curve |
| Leave-region-out | Whole regions of CONUS withheld in turn | Transfer across climates; the hardest case |
| Held-out water years | The last two water years withheld everywhere; the NISAR period scored separately | Guards against tuning to particular storms |

**Metrics.**

- **Step A:** correlation and unbiased RMSE at withheld probes.
- **Step B:** per-basin rank correlation between pre-storm soil moisture and runoff coefficient. Out-of-sample error for runoff coefficient and peak, with and without the fused product.
- **Added value:** partial correlation controlling for SMAP L4 and antecedent rainfall, with paired tests across held-out basins.
- **Stratification:** basin area, sensor distance, feature dissimilarity to training sites, aridity, vegetation and event size.

**Decision rule.** The hypothesis is supported if the median skill gain over SMAP L4 plus antecedent rainfall is positive at the 10 km exclusion buffer and declines with distance.

## Risks and open items

The main risk is that SMAP L4 is hard to beat: over the US its runoff skill comes mostly from gauged rainfall.

- **Narrow sweet spot.** Low vegetation often means a dry climate, where soil moisture matters less for runoff.
- **Small-basin noise.** Rainfall error grows as basins shrink, and few gauged basins are under 100 km².
- **Short NISAR record.** Phase 1 depends on Sentinel-1 for fine-scale pattern.
- **Unknown GNSS-IR yield.** Stations need the L2C signal, a choke-ring antenna and flat, open ground. Suitable stations are likely concentrated in the West.

Four checks come before any fusion modeling:

1. Count the basins across CONUS that pass the filters, and their distance to the nearest sensor.
2. Screen GNSS stations for GNSS-IR suitability.
3. Confirm that pre-storm SMAP L4 soil moisture tracks runoff coefficient in the candidate basins.
4. Test whether probe-minus-land-model residuals are structured. If they are white noise, fusion has little to add.

## Sources

- [Crow et al. 2018, GRL](https://repository.library.noaa.gov/view/noaa/31848/noaa_31848_DS1.pdf) (event definition)
- [Crow, Dong & Reichle 2022, WRR](https://smap.jpl.nasa.gov/internal_resources/720/Crow_2022.pdf) (SMAP L4 and runoff coefficient)
- [Webb et al. 2025, J. Hydrometeorology](https://pubs.usgs.gov/publication/70265923) (atmospheric-river thresholds)
- [Massari et al. 2023, J. Hydrology](https://www.research.unipd.it/retrieve/6e4fba6c-dda4-43c6-9679-aba3262fb90f/Massari_etAl_2023_JoH.pdf) (depth and antecedent rainfall)
- [Reichle et al. 2021, J. Hydrometeorology](https://umimpact.umt.edu/en/publications/the-contributions-of-gauge-based-precipitation-and-smap-brightnes/) (where SMAP L4 skill comes from)
- [Wakigari & Leconte 2023, Hydrology](https://www.mdpi.com/2306-5338/10/2/31) (conditional merging)
- [Halter et al. 2025, Landslides](https://link.springer.com/article/10.1007/s10346-025-02599-4) (sensor value versus distance)
- [WLDAS README](https://hydro1.gesdisc.eosdis.nasa.gov/data/WLDAS/WLDAS_NOAHMP001_DA1.D1.0/doc/README.WLDAS.D1.0.pdf), [National Water Model retrospective](https://registry.opendata.aws/nwm-archive/), [NSIDC-0779](https://nsidc.org/data/NSIDC-0779/versions/1), [SMAP-HydroBlocks](https://repository.library.noaa.gov/view/noaa/43160) (baselines)
- [GAGES-II](https://catalog.data.gov/dataset/gages-ii-geospatial-attributes-of-gages-for-evaluating-streamflow), [CAMELSH](https://www.pnnl.gov/publications/camelsh-large-sample-hourly-hydrometeorological-dataset-and-attributes-watershed-scale) (basins and streamflow)
- [gnssrefl soil moisture documentation](https://gnssrefl.readthedocs.io/en/latest/pages/README_vwc.html), [NISAR data user guide](https://nisar-docs.asf.alaska.edu/products-overview/) (GNSS-IR processing; NISAR dates)
