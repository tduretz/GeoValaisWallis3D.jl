# GeoValaisWallis3D.jl

[![CI](https://github.com/tduretz/GeoValaisWallis3D.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/tduretz/GeoValaisWallis3D.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://tduretz.github.io/GeoValaisWallis3D.jl/dev/)

3D geological and geophysical model of the Valais/Wallis region (Switzerland), from the topographic surface down to
below the Moho, built with [GeophysicalModelGenerator.jl](https://github.com/JuliaGeodynamics/GeophysicalModelGenerator.jl),
which brings together data coming from different sources. The model comes on a rectilinear grid and on a curvilinear
mesh whose levels follow the topography, the base of the sediments, the Conrad and the Moho, for subsequent computations.

![The model on the curvilinear mesh](figures/curvilinear/overview.jpg)

**Documentation: <https://tduretz.github.io/GeoValaisWallis3D.jl/dev/>**: the data sources and their licences, the
model, both grids, geology, gravity, seismicity, seismic subsoil classes, the figures and the API.

## Quick start

```bash
git clone https://github.com/tduretz/GeoValaisWallis3D.jl.git GeoValaisWallis3D   # ValaisRawilWaves looks for this directory name
cd GeoValaisWallis3D
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -t auto examples/rectilinear/build_valais_model.jl    # or examples/curvilinear/build_valais_model.jl
```

The input data (open data of swisstopo, GFZ, ETH Zurich, the SED and BAFU; ≈ 5 GB on the first run) are downloaded to
`data/raw/`, or `$GEOVALAIS_DATADIR/raw` if set; outputs go to `data/output/`. No data files are stored in the
repository. Sources and licences: [Data sources](https://tduretz.github.io/GeoValaisWallis3D.jl/dev/data).
