# Gravity

## Gravity anomalies

```bash
julia --project=. -t auto examples/gravity_maps.jl      # ~20 s, after a ~10 s download
```

[`gravity_maps`](@ref) grids the swisstopo Bouguer anomaly on the model surface (cell centres at `dx`), twice:
from the 1:100 000 atlas points (`Bouguer_mGal`, inverse-distance weighting, NaN more than 5 km from a
point) and from the 1:500 000 contour lines (`Bouguer500k_mGal`, smoother, and complete on the Italian
side). swisstopo publishes no free-air map, so the free-air anomaly is computed as **FA = BA + g_topo**.
g_topo is the attraction of the topography between sea level and the swissALTIRegio surface at
2670 kg/m³, i.e. the complete Bouguer correction. It is computed with exact prisms next to each point,
line masses at 250 m out to 10 km, and at 1 km out to 100 km, with Earth curvature. At the 177 LSN2004
stations, where the free-air anomaly is known exactly (g − γ, GRS80, LN02 heights), the map method is
off by −3.6 ± 2.6 mGal (max 10 mGal), on a free-air range of −134…206 mGal. The mean offset probably
comes from the terrain beyond 100 km (the atlas reduction goes to 167 km) and the normal-gravity
formula of the atlas.

[`write_gravity_paraview`](@ref) writes `data/output/valais_gravity.vts`: the surface, raised 20 m to draw
over `valais_surface.vts`, with `Bouguer_mGal`, `Bouguer500k_mGal`, `FreeAir_mGal`,
`FreeAir500k_mGal`, `TopoAttraction_mGal`. It also writes the stations as points:
`valais_gravity_atlas.vtu` and `valais_gravity_network.vtu` (exact and map free-air anomaly, misfit).

### On the rectilinear grid

**Gravity.** The complete Bouguer anomaly is shown from the 1:100 000 atlas points and from the 1:500 000 contours. The
attraction of the topography is computed by this package, and the free-air anomaly is their sum. The triangles are the
LSN2004 stations, where the free-air anomaly is known exactly (see above).

![Gravity anomalies](figures/rectilinear/gravity.jpg)

### On the curvilinear mesh

**Gravity.** The attraction of the topography (sea level to the surface, 2670 kg/m³), computed by GMG `voxel_grav` on
two curvilinear layers whose top is the topography: 250 m columns out to 10 km, then 1 km columns out to 100 km.

| comparison | mean | std | range |
|:---|:---|:---|:---|
| GMG − the package's prisms and line masses, at 1 km stations | 2.3 mGal | 1.3 mGal | −1.9 to 6.1 mGal |

The GMG grids are flat, while the package accounts for the curvature of the Earth.

![Gravity](figures/curvilinear/gravity.jpg)

## Isostatic residual

```bash
julia --project=figures -t auto figures/isostasy/make_figure.jl    # a few minutes, after a 2.5 MB download
```

The topography of the Alps is held up by a crustal root, but only at long wavelengths: published effective elastic
thicknesses for the Alps range from about 20 km (Lyon-Caen & Molnar 1989) to 30–40 km (Macario et al. 1995; Pfiffner
et al. 2002). The plate spreads the load over several hundred km, much farther than the model box. [`isostatic_residual`](@ref)
therefore works in three steps:

1. **Load.** [`fetch_regional_relief`](@ref) puts the SRTM15+ relief (Tozer et al. 2019, 1′, one tile of the GMT data
   server) on an LV95 grid 300 km beyond the region, at 2 km. The load has the reduction density of the Swiss Bouguer
   anomalies (2670 kg/m³); at sea, the depth is converted to an equivalent rock load.
2. **Root.** [`flexural_root`](@ref) gives the deflection of the Moho under that load for a thin elastic plate,
   w(k) = (ρ_c/Δρ) h(k) / (1 + D k⁴/(Δρ g)), with D = E Tₑ³/12(1 − ν²), Δρ = 400 kg/m³ between mantle and crust,
   E = 10¹¹ Pa and ν = 0.25. Tₑ = 0 gives Airy isostasy.
3. **Gravity of the root.** [`parker_gz`](@ref) sums Parker's (1973) series (4 terms) for the attraction at sea level
   of the deflected Moho, relative to a flat reference Moho at z₀ = 32 km.

`residual = bouguer − groot` on the model grid, from the atlas points (`residual`) and from the 1:500 000 contours
(`residual500k`). The result also gives `moho_flex`, the Moho that the flexure predicts, next to the European Moho of
Spada et al. (2013), `moho_spada`. [`write_isostasy_paraview`](@ref) writes `valais_isostasy.vts` (surface, with
`Bouguer_mGal`, `RootGravity_mGal`, `IsostaticResidual_mGal`, …) and `valais_moho_flexural.vts` (the predicted Moho
at its depth, with `MohoFlexural_km`, `MohoSpada_km`, `FlexuralMinusSpada_km`).

| Tₑ [km] | root gravity, mean [mGal] | residual, mean ± sd [mGal] | Spada − flexural Moho depth, mean (rms) [km] |
|:---|:---|:---|:---|
| 0 (Airy) | −140 | +10 ± 29 | −1.1 (6.1) |
| 10 | −130 | +1 ± 32 | +1.3 (5.0) |
| 20 | −117 | −13 ± 35 | +3.0 (5.7) |
| 30 | −103 | −27 ± 35 | +4.3 (6.5) |
| 40 | −91 | −39 ± 36 | +5.4 (7.3) |

(Bouguer anomaly from the atlas points: mean −130 mGal over the region.)

- **The root is smooth.** For Tₑ = 20–40 km, its attraction varies by less than 25 mGal across the region, and the
  predicted Moho stays at 37–41 km depth. Most of the structure in the Bouguer anomaly is therefore not the isostatic
  root of the present topography.
- **More root than the topography supports.** For the published Tₑ, the residual is negative (−13 to −39 mGal) and the
  Spada Moho lies 3–5 km below the flexural one on average, up to ~15 km in the south-east, where the European Moho
  plunges under the Adriatic plate. The root is held down by more than the topography, as Lyon-Caen & Molnar (1989)
  concluded for the whole belt (loads in the plate, such as the pull of the slab). Airy isostasy fits the Spada Moho
  on average (−1 km, rms 6 km): the deep European Moho of the Valais and the high topography happen to balance
  locally, but a plate this rigid cannot produce that balance from the topography alone.
- **Ivrea body.** The residual reaches +150 mGal in the south-east corner: the dense Ivrea body, which neither the
  topography nor the Moho accounts for.
- **Trade-offs.** z₀ and Δρ shift the mean of the residual and of the predicted Moho together; the spatial pattern
  and the conclusions above do not depend on them. The anomalies are computed at sea level, not at the station
  heights (an upward continuation of 1–3 km over sources 30–60 km deep changes them by a few %).

![Isostatic residual](figures/isostasy/isostasy.jpg)

## Density inversion

GeophysicalModelGenerator ≥ 0.10.1 provides the adjoint of its gravity code (`voxel_grav_adjoint`), and
`normal_gravity` (GRS80), which this package now uses instead of its own. On top of them:

- [`density_on_grid`](@ref) averages a density model onto the nodes of a coarser grid. Spacing may vary, and the
  grid may be padded laterally beyond the model.
- [`bouguer_contrast`](@ref) turns it into the contrast a complete Bouguer anomaly sees: ρ − 2670 above sea level,
  ρ − the mean of each depth level below it.
- [`invert_density`](@ref) solves for the density change that explains a Bouguer anomaly at arbitrary stations,
  using LSQR (Krylov.jl) as in the GMG documentation. It uses Li & Oldenburg depth weighting, adds a
  regional plane, and stops when the misfit reaches the data error. It runs on a GPU with `backend`.
- [`interpolate_nodes`](@ref) maps the result back onto the model grid.

ValaisRawilWaves (`scripts/07_density_inversion.jl`) applies this to the wave-propagation model and the
atlas points.

### On the rectilinear grid

**Density inversion of the Bouguer anomaly** with the new adjoint gravity code of GeophysicalModelGenerator
(`voxel_grav` + `voxel_grav_adjoint`, GMG ≥ 0.10.1) and LSQR, through [`invert_density`](@ref).
- **Starting model:** the density of the 3D model (3D-ALPS densities, 2000 kg/m³ for the Quaternary).
- **Grid:** averaged onto a 1 km grid padded by 20 km on every side.
- **Data:** fits the atlas points (σ = 2 mGal) with Li & Oldenburg depth weighting and a regional plane.
- **Stopping:** at the discrepancy principle.
- **Run:** 8168 points and ≈ 1.0 M unknowns; LSQR stops after 62 iterations (71 s on an Apple M2 Max GPU).
- **Result:** the rms misfit in the model region drops from 18.1 to 1.9 mGal. The largest change is the dense Ivrea body
  in the south-east (+200 kg/m³ and more): the starting model is too light there.

The figure shows:
- top: the observed anomaly and the residuals of the starting and inverted models;
- middle: the density change at four depths;
- bottom: the A–A' section and the convergence.

![Density inversion of the Bouguer anomaly](figures/rectilinear/density.jpg)

### On the curvilinear mesh

**Density inversion.** The Bouguer anomaly (8168 atlas points) is inverted on a curvilinear mesh:
- columns every 1 km, with 20 km of padding;
- levels that follow the same surfaces;
- 170 × 135 × 65 = 1.49 M unknowns, and no air nodes, hence no rock fractions.

The density of a node is the mean of the 250 m model over its dual cell, at depths below the local topography. The
reference is 2670 kg/m³ above sea level and the mean density per 500 m depth bin below it.

| inversion | unknowns | LSQR iterations | time on the Apple M2 Max GPU | rms misfit, start → final |
|:---|:---|:---|:---|:---|
| curvilinear mesh (this folder) | 1.49 M | 65 | 134 s | 19.4 → 1.9 mGal |
| rectilinear grid (rectilinear grid (above)) | 1.0 M | 62 | 71 s | 18.1 → 1.9 mGal |

The padding of the curvilinear inversion holds the model (topography, 3D-ALPS, Moho) instead of uniform densities. Its
starting model has the tapered Adriatic wedge and the synthetic Quaternary fill east of Visp, which the rectilinear run
predates: the lighter wedge leaves more of the Ivrea anomaly to the inversion, and the Ivrea body again needs about
+200 kg/m³.

![Density inversion](figures/curvilinear/density.jpg)

## Glaciers and lakes

**Glaciers and lakes.** `glaciers = true` and `lakes = true` (off by default) put glacier ice and lake water between the
topography and the glacier bed (Swiss Glacier Thickness R2020, Grab et al. 2021) or the lake floor (swissBATHY3D):
48.3 km³ of ice (up to 763 m, Aletsch) and 13.0 km³ of water (Lac Léman, up to 250 m) in the region. The top level of
the mesh stays the topography, so both lie in the 25 m layer.
- **Gravity:** at the atlas points they change gravity by −10 to +1 mGal: the stations are almost all in the valleys.
- **No gain in the misfit.** At the 102 stations where they lower gravity by more than 1 mGal, the starting model of the
  inversion is already 11 mGal lighter than observed. Either the atlas reduction already accounts for the ice and
  lakes, or the crystalline massifs under the glaciers are denser than in 3D-ALPS. The gravity figures therefore leave
  them off.

![Glaciers and lakes](figures/curvilinear/glaciers.jpg)
