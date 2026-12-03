```@raw html
---
layout: home

hero:
  name: GeoValaisWallis3D.jl
  text: A 3D model of the Valais
  tagline: Geology and geophysics of the Valais/Wallis region (Switzerland), from the topography down to below the Moho, built with GeophysicalModelGenerator.jl.
  image:
    src: /hero.webp
    alt: Fence diagram of the model on the curvilinear mesh, with the tectonic map, glaciers, lakes and earthquakes
  actions:
    - theme: brand
      text: Getting started
      link: /getting_started
    - theme: alt
      text: Data sources
      link: /data
    - theme: alt
      text: API reference
      link: /api
    - theme: alt
      text: View on GitHub
      link: https://github.com/tduretz/GeoValaisWallis3D.jl

features:
  - icon: 🗺️
    title: Data sources
    details: Open data from swisstopo, 3D-ALPS, the Spada Moho, the Nappe de Morcles model, the SED catalogue and the BAFU subsoil classes, downloaded on first use.
    link: /data
  - icon: 🧱
    title: The model
    details: Phases, Vp, Vs, density and temperature, from the topography down to below the Moho, in Swiss LV95 coordinates.
    link: /model
  - icon: 📐
    title: Two grids
    details: A rectilinear grid with 25 m levels in the Quaternary fill, and a curvilinear mesh whose levels follow the topography, the sediments, the Conrad and the Moho.
    link: /model#Two-grids
  - icon: 🏔️
    title: Geology
    details: The Tectonic Map of Switzerland on the relief, and the 3D model of the Nappe de Morcles on both grids.
    link: /geology
  - icon: ⚖️
    title: Gravity
    details: Bouguer and free-air anomalies, and a density inversion of the Bouguer anomaly with the adjoint gravity code of GeophysicalModelGenerator.
    link: /gravity
  - icon: 📈
    title: Seismicity and subsoil
    details: The SED earthquake catalogue since 1524, focal mechanisms, and the SIA 261 seismic subsoil classes of the Rhône valley.
    link: /seismicity
---
```

## What is GeoValaisWallis3D.jl?

GeoValaisWallis3D.jl builds a 3D geological and geophysical model of the Valais/Wallis region (Switzerland), from the
topographic surface down to below the Moho. It is built with
[GeophysicalModelGenerator.jl](https://github.com/JuliaGeodynamics/GeophysicalModelGenerator.jl), which brings together
data coming from different sources. The model comes on two grids, rectilinear and curvilinear, which can then be employed
for subsequent computations, e.g. the wave simulations of
[SeismicWavePC.jl](https://github.com/JuliaGeodynamics/SeismicWavePC.jl).

```julia
using GeoValaisWallis3D            # re-exports GeophysicalModelGenerator
res = build_valais_model(valais_region(); dx = 0.25, dz_fine = 0.025)       # rectilinear grid
cur = build_valais_curvilinear_model(valais_region(); dx = 0.25)            # curvilinear mesh
```
