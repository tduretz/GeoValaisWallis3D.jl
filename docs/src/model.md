# Model

The geomodel goes from the topographic surface down to below the Moho. It is built on two grids, rectilinear and
curvilinear, which share the data, the interfaces and the material rules.

## Coordinates

Swiss LV95 (EPSG:2056), km (`x` easting, `y` northing, `z` elevation). The grids are described in
[Rectilinear grid](rectilinear.md) and [Curvilinear mesh](curvilinear.md).

## Phases

[`PHASES`](@ref): `0` air, `1` Quaternary deposits, `2` consolidated sediments (Alpine sedimentary nappes), `3` upper crust,
`4` lower crust, `5` mantle, `6` Adriatic mantle wedge (Ivrea body), `7` glacier ice, `8` lake water, `9` **synthetic**
Quaternary fill (east of Visp, where swissBEDROCK has no data; see below).

- Ice and water (`glaciers = true`, `lakes = true`; off by default): between the topography and the glacier bed
  (Grab et al. 2021) or the lake floor (swissBATHY3D). The topography is the surface of the ice and the lakes, and
  swissBEDROCK counts the Quaternary from the glacier bed and the lake floor. Without these options the glaciers are
  rock, and under the lakes the Quaternary starts at the water surface (the bedrock is too high by the water depth).
  Ice: Vp 3.8, Vs 1.9 km/s, 917 kg/m³; water: Vp 1.48 km/s, Vs 0, 1000 kg/m³.
- Quaternary base = solid surface − swissBEDROCK thickness (0 outside Switzerland); the solid surface is the
  topography, or the glacier bed / lake floor with `glaciers` / `lakes`.
  With `min_fill = 0.5` (default 0), deposits that fill less than half of the column's top cell are dropped.
- Synthetic Quaternary fill (phase `9`, `synthetic_fill = true` by default): see the next section.
- Base of consolidated sediments = 3D-ALPS top of upper crust (≤ bedrock).
- Upper/lower crust boundary at the 3D-ALPS fraction of crystalline-crust thickness, scaled to the Spada Moho.
- Inside the Morcles model box, its formations override the geology below the bedrock surface
  (basement → upper crust, sedimentary units → consolidated sediments; field `MorclesUnit`).
- Adriatic mantle wedge (Ivrea body): below the Adriatic Moho of Spada et al. (2013), which exists only in the
  south-east corner. Its base ([`wedge_base`](@ref)) is the European Moho at more than `wedge_taper` km (default 20) from
  the western edge of the Adriatic Moho data, and rises linearly to the Adriatic Moho at that edge. The wedge thus thins
  to a tip, with European crust below it, instead of ending in a vertical wall where the data stop (about 34 km high,
  from 19 to 53 km depth). In the region, the wedge is at most 25 km thick and does not reach the European Moho.


## Synthetic Quaternary fill east of Visp

swissBEDROCK (Release 1) ends in the Rhône valley at E ≈ 2634.3 km, just east of Visp, with 250–320 m of fill in its
last section. The plain from Visp to Brig has no data: in swissBEDROCK, and so in the model without correction, the
bedrock reaches the surface there. The release notes do not mention it; outside its regional updates, swissBEDROCK keeps
the national model of 2015 (version 221104), which does not cover this part of the valley.

[`synthetic_quaternary_fill`](@ref) fills it with a valley-shaped guess. On the valley floor east of the end of
swissBEDROCK (the Quaternary of the tectonic map with a slope below 5°, connected to the swissBEDROCK fill), the thickness
is `Hmax (1 − exp(−d / L))`, `d` the distance to the edge of the valley floor, with `Hmax` = 430 m and `L` = 260 m: the
least-squares fit to swissBEDROCK in the plain from Sierre to Visp (rms misfit 87 m). The valley is shallower than this
profile at the end of swissBEDROCK (the last 700 m of data are 0.54 times the profile on the same cells): the profile is
scaled by that ratio there and recovers linearly to the full profile 3 km to the east (`taper`), so that the fill does
not jump at the end of the data. The fill covers 6.6 km² from Visp to Brig, up to 360 m thick (mean 180 m).

The models put it in its own phase, `PHASES.synthetic_quaternary` (9), with the velocity law of the Quaternary unless
`velocities` gives one for `synthetic_quaternary`: it is never mistaken for data, and can be changed or removed on its
own. `synthetic_fill = false` in [`valais_model_maps`](@ref), [`build_valais_model`](@ref),
[`valais_curvilinear_maps`](@ref), [`build_valais_curvilinear_model`](@ref) and [`curvilinear_density_model`](@ref) leaves
the valley without fill, as in swissBEDROCK. The surface output of [`build_valais_model`](@ref) has its thickness
(`SyntheticQuaternaryThickness`). The figures are made by `figures/synthetic_fill/make_figure.jl` and
`make_3d.jl` (GLMakie).

![The synthetic Quaternary fill east of Visp](figures/synthetic_fill/synthetic_fill.jpg)

![The sedimentary infill of the Rhône valley in 3D](figures/synthetic_fill/rhone_infill_3d.jpg)

## Units, contacts and their order

The rules above are written once, as a stack of units in each column. This follows two ideas of the Structural
Topology Model (STM) of Monti et al. (2026, [doi:10.5194/egusphere-2026-5626](https://doi.org/10.5194/egusphere-2026-5626)).
It is a simple version of them, for a model that is mostly layered:

- **Units and the boundaries between them are explicit** (STM: a graph of units and boundaries, each boundary with the
  units on its two sides). [`column_units`](@ref) lists the units of a column from the air to the mantle with their
  tops and bottoms. [`interface_contacts`](@ref) gives the units on both sides of an interface in every column. An
  interface is a contact only where they differ. For example, the base of the Adriatic wedge is a contact of Adriatic
  mantle over upper crust or over lower crust, and the Conrad is no contact where it lies inside the wedge. A node exactly on a boundary takes the unit below it, or with `interface_above` the unit above it
  (never air). This convention follows from the contact, so it cannot place a unit where it does not lie: before, the
  Moho under the wedge got one node of lower crust between two mantles (issue #16).
- **The units follow an order** (STM: the Structural Level, a scalar field that orders units from deep to shallow).
  Here the order is fixed: mantle → lower crust → upper crust → consolidated sediments → Quaternary → ice or water →
  air. [`check_phase_order`](@ref) finds the columns of any model or mesh whose phases break it. The Adriatic mantle
  wedge is an emplaced body, not a layer of this order: it lies over the mantle or the crust, below the sediments.
  Inside the Morcles model, upper crust and consolidated sediments may alternate, because the nappes are folded. In STM
  terms, Morcles is a set of lower-order units nested in two higher-order ones.

Not taken from STM: conformable or unconformable boundaries (the bedding and schistosity of GeoCover are available as
points, [`geocover_planes`](@ref), but do not orient the units of the model) and Structural Domains
(e.g. fault damage zones as volumes).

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
