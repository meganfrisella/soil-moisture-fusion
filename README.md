# soil-moisture-fusion

## Goal

Fuse ground and satellite soil moisture products to produce a soil moisture product with high spatiotemporal resolution. 
Evaluate added benefit in hazard prediction/forecasting over existing soil moisture products (ground sensors or satellite products alone).
Potential target applications include storm / atmospheric river runoff and landslides. 

## Environment setup

```
pixi shell
```

## Data Exploration

### Station and NISAR footprint maps

| Western Washington (GAIA domain) | Eastern Washington |
| --- | --- |
| [![Western Washington station and NISAR footprint map](site/stations/western_washington/station_map.png)](https://meganfrisella.github.io/soil-moisture-fusion/stations/western_washington/) | [![Eastern Washington station and NISAR footprint map](site/stations/eastern_washington/station_map.png)](https://meganfrisella.github.io/soil-moisture-fusion/stations/eastern_washington/) |

### NISAR SME2 maps

| Western Washington (GAIA domain) | Eastern Washington |
| --- | --- |
| [![Western Washington DSG soil moisture map](docs/figures/nisar_sme2/western_washington_dsg_max_coverage.png)](https://meganfrisella.github.io/soil-moisture-fusion/sme2/western_washington/) | [![Eastern Washington DSG soil moisture map](docs/figures/nisar_sme2/eastern_washington_dsg_max_coverage.png)](https://meganfrisella.github.io/soil-moisture-fusion/sme2/eastern_washington/) |

### Data provenance

[![Eastern Washington data provenance graph](site/data_provenance/dependencies.png)](https://meganfrisella.github.io/soil-moisture-fusion/data_provenance/)

## Misc

[interesting](https://gaia-hazlab.github.io/gwl-space-time-smooth/twin/assets/static_resolution.png) [visualizations](https://gaia-hazlab.github.io/gwl-space-time-smooth/twin/assets/observability.png) [of](https://gaia-hazlab.github.io/gwl-space-time-smooth/twin/assets/observing_system.png) [heterogeneous](https://gaia-hazlab.github.io/gwl-space-time-smooth/twin/assets/observing_spacetime.png) resolution
