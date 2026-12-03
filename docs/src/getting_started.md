# Getting started

## Installation

```bash
git clone https://github.com/tduretz/GeoValaisWallis3D.jl.git GeoValaisWallis3D   # see the note below
cd GeoValaisWallis3D
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -t auto examples/rectilinear/build_valais_model.jl    # or examples/curvilinear/build_valais_model.jl
```

The package and module are called `GeoValaisWallis3D`; only the repository has the `.jl`. Clone it into a directory
`GeoValaisWallis3D`, as above: [ValaisRawilWaves](https://github.com/tduretz/ValaisRawilWaves) finds it there, next to its
own checkout (`path = "../GeoValaisWallis3D"`).

## A first model

```julia
using GeoValaisWallis3D            # re-exports GeophysicalModelGenerator
res = build_valais_model(valais_region(); dx = 0.25, dz_fine = 0.025)       # rectilinear grid
cur = build_valais_curvilinear_model(valais_region(); dx = 0.25)            # curvilinear mesh
```

Building a model block by block, and the options of each grid: [Rectilinear grid](rectilinear.md) and
[Curvilinear mesh](curvilinear.md).

Open `data/output/*.vts` in ParaView. To hide the air: colour by e.g. `Vs`, open the Color Map Editor,
click the gear icon (advanced properties) and set **NaN Opacity** to 0 — or apply a Threshold on `Phases` ≥ 1.

## Input data

Data are downloaded on first use to `data/raw/` (or `$GEOVALAIS_DATADIR/raw` if set, e.g. on a cluster scratch file
system; first run ≈ 5 GB transferred, mostly swissBEDROCK tiles; the cache is small); outputs go to `data/output/`. Both
are git-ignored, no data files are stored in the GeoValaisWallis3D.jl repository. The `unzip` command is needed for the
3D-ALPS-TR and Morcles archives. The data sets are listed in [Data sources](data.md).

## Repository layout

The model is built on two grids (curvilinear and rectilinear). Each grid has its own folder under `figures/`, with its
figure script and images:

```
src/                     the package (data access, interfaces, material rules, gravity); src/curvilinear.jl: the curvilinear mesh
examples/rectilinear/    build the rectilinear model and write ParaView files
examples/curvilinear/    build the curvilinear model and write ParaView files
examples/                gravity_maps.jl, subsoil_classes.jl: data sets that do not depend on the grid
figures/                 Julia environment of the figure scripts (CairoMakie, GLMakie, Metal)
figures/rectilinear/     model on a rectilinear grid: make_figures.jl, images
figures/curvilinear/     model on a curvilinear (terrain-following) mesh of GMG: make_figures.jl, images
docs/                    this documentation
test/                    tests
```

## Figures

```bash
julia --project=figures -e 'using Pkg; Pkg.instantiate()'
GVW_BACKEND=metal julia --project=figures -t auto figures/rectilinear/make_figures.jl   # writes figures/rectilinear/*.jpg
GVW_BACKEND=metal julia --project=figures -t auto figures/curvilinear/make_figures.jl   # writes figures/curvilinear/*.jpg
```

The `figures` environment adds CairoMakie, GLMakie and Metal to the package. The options of each script are on the
page of its grid ([rectilinear](rectilinear.md#Making-the-figures), [curvilinear](curvilinear.md#Making-the-figures));
images are converted to JPEG with ImageMagick's `magick`.

## Tests

```bash
julia --project=. -e 'using Pkg; Pkg.test()'                         # offline
GVW_ONLINE_TESTS=true julia --project=. -e 'using Pkg; Pkg.test()'   # with downloads
```

## Documentation

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl     # writes docs/build/
```

`docs/make.jl` copies the images of `figures/` into the documentation; Node.js comes as a Julia artifact.
