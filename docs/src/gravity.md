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
