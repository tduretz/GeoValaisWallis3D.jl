# API reference

```@meta
CurrentModule = GeoValaisWallis3D
```

The exported functions, types and constants, by topic. `GeoValaisWallis3D` re-exports GeophysicalModelGenerator,
whose functions are documented in the
[GeophysicalModelGenerator.jl documentation](https://juliageodynamics.github.io/GeophysicalModelGenerator.jl/dev/).

```@docs
GeoValaisWallis3D
```

## Region, coordinates, data directory

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["GeoValaisWallis3D.jl", "region.jl"]
Order = [:constant, :type, :function]
Private = false
```

## Topography, Quaternary, glaciers and lakes

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["topography.jl", "bedrock.jl", "glaciers_lakes.jl"]
Private = false
```

## LGM ice

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["lgm.jl"]
Private = false
```

## Geology and crust

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["tectonics.jl", "structures.jl", "moho.jl", "alps3d.jl", "morcles.jl"]
Private = false
```

## Rectilinear model

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["grid.jl", "velocity.jl", "model.jl"]
Private = false
```

```@docs
top_cell_height
```

## Curvilinear mesh

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["curvilinear.jl"]
Private = false
```

## Gravity

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["gravity.jl", "isostasy.jl"]
Private = false
```

## Seismicity

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["seismicity.jl"]
Private = false
```

## Population

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["population.jl"]
Private = false
```

## Seismic subsoil classes

```@autodocs
Modules = [GeoValaisWallis3D]
Pages = ["subsoil.jl"]
Private = false
```
