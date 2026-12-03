# Curvilinear mesh

GeophysicalModelGenerator.jl 0.10.2 can build curvilinear meshes with `curvilinear_grid` and `deform_grid`. Their
horizontal grid levels follow surfaces, and `voxel_grav` computes the gravity of such a mesh. The package redoes its
analysis on such a mesh. The rectilinear grid ([`build_valais_model`](@ref)) and its figures are in
[Rectilinear grid](rectilinear.md).

## The mesh

[`valais_curvilinear_maps`](@ref) / [`build_valais_curvilinear_model`](@ref) ([src/curvilinear.jl](https://github.com/tduretz/GeoValaisWallis3D.jl/blob/main/src/curvilinear.jl)) build a
mesh with 250 m columns. Its levels follow these surfaces, from top to bottom ([`meshing_surfaces`](@ref)):

| surface | data | level | cells in the layer below (spacing where thickest) |
|:---|:---|:---|:---|
| topography | swissALTIRegio | 288 | 40 (25 m) |
| base of the near-surface layer | 1 km below the topography (≥ 250 m, ≤ half-way to the next surface) | 248 | 73 (100 m) |
| base of the consolidated sediments | 3D-ALPS / swissBEDROCK | 175 | 77 (500 m) |
| Conrad | 3D-ALPS, scaled to the Spada Moho | 98 | 59 (500 m) |
| European Moho | Spada et al. (2013) | 39 | 38 (1 km) |
| bottom | −70 km | 1 | |

The mesh has 520 × 380 × 288 = 56.9 M nodes, and none of them lies in the air.

These are the interfaces that can be meshed: they span the whole region and never cross.

- **Exact grid levels:** the topography, the Conrad, the European Moho and the bottom are grid levels in every column.
- **Base of the consolidated sediments:** this is a grid level too, except in the 3.7 % of the columns where the
  sediments pinch out (crystalline massifs). There the mesh keeps a minimum layer thickness, and the grid level lies up
  to 323 m below the interface.
- **Not meshable:**
  - The base of the Quaternary is absent in 80 % of the columns. It lies inside the 25 m layer, whose base is 1 km
    deep, while the deposits are at most 1 km thick.
  - The Adriatic mantle wedge: its top (the Adriatic Moho) and its base cross the Conrad.

  Both remain boundaries between materials. The material rules are the same as on the rectilinear grid (a shared
  `_model_point`), applied at every node.

Example: `julia --project=. -t auto examples/curvilinear/build_valais_model.jl`.

`spacing = :sbp` places the points of each layer at the nodes of a summation-by-parts grid, as used by SeismicWavePC.jl.

## Meshes for SeismicWavePC

SeismicWavePC (≥ 0.2.0) simulates waves on such meshes with summation-by-parts (SBP) finite differences, and has its own
requirements. `valais_curvilinear_maps` meets them with these options:

- **`columns = :sbp`.** The columns sit at the SBP nodes from edge to edge of the region (`sbp_nodes`). The rasters are
  read at `dx_data` and interpolated onto the columns.
- **`spacing = :sbp`.** The levels of each layer sit at SBP nodes.
- **`interface_above = true`.** A node on a meshed interface takes the material above it, the solver's convention. The
  material above is the unit above in the column ([`column_units`](@ref)), never air. On a crystalline outcrop, where the base of the sediments
  reaches the topography, the surface node keeps the upper crust. `interface_contacts(maps.interfaces, :moho_eu)` gives
  the units on both sides of an interface in every column: in the whole Valais, the European Moho has lower crust above it in every column (the tapered Adriatic wedge does not
  reach it), and the Conrad lies inside the wedge in 958 columns (see [Units, contacts and their order](model.md#Units,-contacts-and-their-order)).
- **Checking a mesh.** `check_phase_order(B.Phases; MorclesUnit = B.MorclesUnit)` finds the columns whose phases are
  out of order from the mantle to the air, e.g. upper crust over lower crust, or the Adriatic wedge above the sediments.
- **`depths` and `interfaces`.**
  - *Why:* the solver splits the mesh into blocks only where the material jumps along the whole width. In the Valais
    only the Moho does that everywhere (lower crust over mantle; on the whole-Valais SBP mesh `find_blocks` finds it with
    the default `jump = 0.05`): the Adriatic wedge breaks the Conrad, and the crystalline outcrops break the base of the
    sediments. A change of vertical spacing at any other grid surface lowers the accuracy there.
  - *Choice:* a wave mesh therefore follows the topography, surfaces parallel to it (e.g. `depths = (1.0, 3.0)`), the
    Conrad and the Moho (`interfaces = (:conrad, :moho)`). The spacing then grows gradually from layer to layer.
- **`heights = false`.** The heights of the whole mesh are not stored. `curvilinear_heights(maps, ix, iy)` and
  [`valais_model_block`](@ref) compute them for the columns of one MPI rank.

The Rawil wave simulations ([ValaisRawilWaves](https://github.com/tduretz/ValaisRawilWaves), `scripts/curvilinear/`)
use these options. [`interpolate_curvilinear`](@ref) carries the density change of the gravity inversion over onto the wave
mesh.

## The mesh in pictures

**Overview.** The fence diagram of the model, with the tectonic map, the glaciers and the lakes on the relief. The cut
faces show the phases, every 4th grid level and the meshed surfaces. On them are the hypocentres of the SED catalogue
since 1975 (M ≥ 1) within 5 km, projected onto the faces. Stars mark historical earthquakes of Mw ≥ 5.5, at the surface
because ECOS gives no depth.

![Overview](figures/curvilinear/overview.jpg)

**The mesh.** Section B–B' with every 4th level and column. The zoom on the Rhône valley at Sion shows every level and
column: the Quaternary fill (yellow) lies in the 25 m levels that follow the topography. On the right, the cell height
in the column at Sion.

![Mesh](figures/curvilinear/mesh.jpg)

**Meshed surfaces.** Maps of the levels of the mesh, with the Quaternary thickness and the Adriatic Moho, which is not
meshed. The red outline marks the columns where the level of the base of the consolidated sediments is pushed down. The
outlines of the glaciers and lakes are on the first two maps.

![Meshed surfaces](figures/curvilinear/layers.jpg)

**Showcase.** One image for posts: the fence diagram (with glaciers, lakes and hypocentres), the mesh at Sion, the
Nappe de Morcles with the earthquakes within 2 km, and the gravity inversion.

![Showcase](figures/curvilinear/showcase.jpg)

## Making the figures

```bash
GVW_BACKEND=metal julia --project=figures -t auto figures/curvilinear/make_figures.jl          # all
julia --project=figures -t auto figures/curvilinear/make_figures.jl mesh layers sections        # some of: overview mesh layers sections subsoil gravity density glaciers seismicity morcles showcase
```

`overview` and `showcase` render their 3D panels with GLMakie, which needs a display. `gravity` and `density` call GMG
`voxel_grav` on curvilinear grids. Their results are cached in `data/output/curvilinear_*.jls`.
