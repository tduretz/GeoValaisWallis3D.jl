# Model

The geomodel goes from the topographic surface down to below the Moho. It is built on two grids, rectilinear and
curvilinear, which share the data, the interfaces and the material rules.

## Coordinates

Swiss LV95 (EPSG:2056), km (`x` easting, `y` northing, `z` elevation). The grids are described in
[Rectilinear grid](rectilinear.md) and [Curvilinear mesh](curvilinear.md).

## Phases

[`PHASES`](@ref): `0` air, `1` Quaternary deposits, `2` consolidated sediments (Alpine sedimentary nappes), `3` upper crust,
`4` lower crust, `5` mantle, `6` Adriatic mantle wedge (Ivrea body), `7` glacier ice, `8` lake water.

- Ice and water (`glaciers = true`, `lakes = true`; off by default): between the topography and the glacier bed
  (Grab et al. 2021) or the lake floor (swissBATHY3D). The topography is the surface of the ice and the lakes, and
  swissBEDROCK counts the Quaternary from the glacier bed and the lake floor. Without these options the glaciers are
  rock, and under the lakes the Quaternary starts at the water surface (the bedrock is too high by the water depth).
  Ice: Vp 3.8, Vs 1.9 km/s, 917 kg/m³; water: Vp 1.48 km/s, Vs 0, 1000 kg/m³.
- Quaternary base = solid surface − swissBEDROCK thickness (0 outside Switzerland); the solid surface is the
  topography, or the glacier bed / lake floor with `glaciers` / `lakes`.
  With `min_fill = 0.5` (default 0), deposits that fill less than half of the column's top cell are dropped.
- Base of consolidated sediments = 3D-ALPS top of upper crust (≤ bedrock).
- Upper/lower crust boundary at the 3D-ALPS fraction of crystalline-crust thickness, scaled to the Spada Moho.
- Inside the Morcles model box, its formations override the geology below the bedrock surface
  (basement → upper crust, sedimentary units → consolidated sediments; field `MorclesUnit`).

## Fields

`Phases`, `Vp`, `Vs` (km/s), `Rho` (kg/m³; 3D-ALPS densities), `Temperature` (°C, 3D-ALPS-TR), `MorclesUnit`.
Velocities are linear in depth below the surface per phase ([`DEFAULT_VELOCITIES`](@ref), [`LayerVelocity`](@ref)) — **first-order
values to be calibrated**, e.g. against Rhône valley Vs profiles. On the rectilinear grid, air cells (`Phases = 0`)
have Vp = Vs = Rho = Temperature = NaN (`air_value` keyword; use `air_value = 0` for solvers that do not accept NaN);
the curvilinear mesh has no air nodes.

## Surface dataset

Topography, bedrock elevation, Quaternary thickness, tectonic units (3 levels), model interfaces and Moho depths. Legend
of all codes in `data/output/legend.csv`.

## Interfaces

**Interfaces of the model.** Each interface comes from one dataset:
- the topography (swissALTIRegio);
- the Quaternary thickness (swissBEDROCK, up to ≈ 600 m under Lake Geneva and the Rhône valley);
- the base of the consolidated sediments and the upper/lower crust boundary (3D-ALPS, scaled to the Spada Moho);
- the European and Adriatic Moho (Spada et al. 2013).

The Adriatic Moho exists only in the south-east corner (Ivrea).

![Model interfaces](figures/rectilinear/layers.jpg)

## Cross-sections

### On the rectilinear grid

**Cross-sections through the 3D model** ([`valais_model_block`](@ref), 250 m grid) along A–A' (N–S through Sion) and B–B'
(W–E along the Rhône valley). The rows show:
- the phases;
- Vs from the first-order velocity laws ([`DEFAULT_VELOCITIES`](@ref), to be calibrated);
- the 3D-ALPS-TR temperature;
- the shallow part, with the Quaternary fill of the valley and the Morcles basement.

The steps in the deep interfaces come from the 20 km grid of 3D-ALPS.

![Cross-sections: phases, Vs, temperature](figures/rectilinear/sections.jpg)

### On the curvilinear mesh

**Sections.** Phases, Vs and temperature at the nodes of sections A–A' and B–B'. Each node is drawn as its dual cell,
so the colours follow the mesh exactly.

![Sections](figures/curvilinear/sections.jpg)

## Two grids

| | [rectilinear grid](rectilinear.md) | [curvilinear mesh](curvilinear.md) |
|:---|:---|:---|
| builder | [`build_valais_model`](@ref), [`valais_model_maps`](@ref) | [`build_valais_curvilinear_model`](@ref), [`valais_curvilinear_maps`](@ref) |
| levels | horizontal; 25 m in the elevation band of the Quaternary fill | follow the topography, base of consolidated sediments, Conrad, European Moho |
| topography | staircase of cells, air cells above it (NaN) | the top grid level; no air nodes |
| gravity inversion | `invert_density(xg, yg, zg, …)`, rock fractions at the surface | `invert_density(Grid, …)` on [`curvilinear_density_model`](@ref) |

Both grids share the data, the interfaces ([`model_interfaces`](@ref)) and the material rules, so the same column gives the
same phases on both.
