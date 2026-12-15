# Data sources

The model brings together these open data sets. They are downloaded on first use (see [Input data](@ref)); no data
files are stored in the repository.

| Component | Dataset | Source / licence | In the package |
|:---|:---|:---|:---|
| Topography | swissALTIRegio (10 m DEM) — Valais window read over HTTP | swisstopo, [data.geo.admin.ch](https://data.geo.admin.ch/browser/index.html#/collections/ch.swisstopo.swissaltiregio), OGD | [`fetch_topography`](@ref) |
| Quaternary deposits | swissBEDROCK3D (release 15 Oct 2026): bedrock elevation, thickness of unconsolidated deposits (10 m) | swisstopo, [swissBEDROCK](https://www.swisstopo.admin.ch/en/3d-swissbedrock-en), OGD | [`fetch_swissbedrock`](@ref); no data east of Visp: [`synthetic_quaternary_fill`](@ref) (phase 9) |
| Surface geology | Tectonic Map of Switzerland 1:500 000 | swisstopo, `ch.swisstopo.geologie-tektonische_karte`, OGD | [`download_tectonic_map`](@ref), [`tectonic_map_on_grid`](@ref) |
| Crustal layers, density | 3D-ALPS (20 km grid): sediments, upper/lower crust, lithospheric mantle | Spooner et al. (2019), [doi:10.5880/GFZ.4.5.2019.004](https://doi.org/10.5880/GFZ.4.5.2019.004), CC BY 4.0 | [`download_3dalps`](@ref), [`alps3d_on_grid`](@ref) |
| Temperature | 3D-ALPS-TR steady-state thermal model | Spooner et al. (2020), [doi:10.5880/GFZ.4.5.2020.007](https://doi.org/10.5880/GFZ.4.5.2020.007), CC BY 4.0 | [`download_3dalps_tr`](@ref), [`temperature_3dalps`](@ref) |
| Moho | European and Adriatic Moho (5 km grid) | Spada et al. (2013, GJI) | [`download_moho_spada`](@ref), [`read_moho_spada`](@ref) |
| Local 3D geology | Nappe de Morcles (18 formations, 50 m voxels) | Thornton et al. (2018), [doi:10.6084/m9.figshare.c.4130759](https://doi.org/10.6084/m9.figshare.c.4130759), CC0 | [`read_morcles`](@ref) |
| Gravity | Gravimetric Atlas of Switzerland 1:100 000 (points, complete Bouguer anomaly, 2670 kg/m³); Gravimetric Map 1:500 000 (Bouguer contours); National Gravity Network LSN2004 (absolute *g*) | swisstopo, map.geo.admin.ch layers `ch.swisstopo.geologie-gravimetrischer_atlas.messpunkte`, `ch.swisstopo.geologie-geodaesie-bouguer_anomalien`, `ch.swisstopo.landesschwerenetz`, OGD | [`fetch_gravity_atlas`](@ref), [`fetch_bouguer_500k`](@ref), [`fetch_gravity_network`](@ref) |
| Glaciers | Swiss Glacier Thickness – Release 2020: glacier bed elevation of the Swiss Glacier Inventory glaciers (10 m) | Grab et al. (2021), ETH Zurich, [doi:10.3929/ethz-b-000434697](https://doi.org/10.3929/ethz-b-000434697), CC BY 4.0 | [`download_glacier_beds`](@ref), [`fetch_glacier_bed`](@ref) |
| Seismicity | SED earthquake catalogue: instrumental since 1975 and historical events (ECOS-09), FDSN event service `eida.ethz.ch` | Swiss Seismological Service (SED), ETH Zurich | [`fetch_seismicity`](@ref) |
| Focal mechanisms | St-Léonard and Anzère sequences: 28 first-motion focal mechanisms, 734 double-difference relocations | Truttmann et al. (2023), [doi:10.5281/zenodo.7855039](https://doi.org/10.5281/zenodo.7855039), CC BY 4.0 | [`fetch_focal_mechanisms`](@ref), [`read_relocations_truttmann2023`](@ref) |
| Lakes | swissBATHY3D: lake-floor elevation (Lac Léman, Lake Thun in the region) | swisstopo, [data.geo.admin.ch](https://data.geo.admin.ch/browser/index.html#/collections/ch.swisstopo.swissbathy3d), OGD | [`fetch_lake_bathymetry`](@ref) |
| Population | Federal censuses 1850–2000 per commune; STATPOP population per hectare (since 2010); commune boundaries since 1850 (generalised); federal register of buildings and dwellings (GWR) | BFS/OFS, [table px-x-4004000000_101](https://www.bfs.admin.ch/asset/en/241082), `ch.bfs.statistik-bevoelkerung_haushalte`, `ch.bfs.historisierte-administrative_grenzen_g1`, [housing-stat](https://public.madd.bfs.admin.ch), free use with source | [`fetch_census_population`](@ref), [`fetch_statpop`](@ref), [`communes_on_grid`](@ref), [`fetch_buildings`](@ref) |
| Seismic subsoil classes | SIA 261 classes A–F, national map incl. the Valais 1:25 000 maps of the Rhône valley (CREALP for the canton, [vs.ch](https://www.vs.ch/web/sdm/cartes-de-sol-de-fondation)); spectral microzonation perimeters | BAFU, `ch.bafu.gefahren-baugrundklassen` (release 4 Mar 2026), `ch.bafu.gefahren-spektral`, OGD | [`download_subsoil_classes`](@ref), [`subsoil_classes_on_grid`](@ref), [`download_spectral_microzonation`](@ref) |

The swisstopo **swissAlps3D (SA3D)** model is not yet publicly downloadable (2026); it can be added when released.

The data sets are shown in pictures on the pages of the [model](model.md), [geology](geology.md), [gravity](gravity.md), [seismicity](seismicity.md), [population](population.md) and [subsoil classes](subsoil.md). The full references are in [References](references.md).
