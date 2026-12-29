# Geology

The surface geology of the region, the bedding and schistosity measured in the field, and the local 3D model of the Nappe de Morcles (Thornton et al. 2018), which replaces the regional geology inside its box.

## Tectonic map

**Overview.** Shaded relief of swissALTIRegio with the tectonic units of the 1:500 000 map, which are written into the
surface dataset. The box marks the Nappe de Morcles 3D model, and the dashed lines the cross-sections A–A' and B–B'
further down.

![Overview: topography and tectonic units](figures/rectilinear/overview.jpg)

## Bedding, schistosity, faults and dykes

```julia
s = geocover_planes()                       # GeoCover planar structures in the region: E, N, dipdir, dip, kind, polarity
write_planes_paraview(s, x, y, topo)        # valais_planes.vtu: points on the topography with Pole and DipVector
```

The orientations measured in the field by the authors of the Geological Atlas of Switzerland 1:25 000, from the vector
data of swisstopo GeoCover (layer `Planar_Structures_PT`). [`download_geocover`](@ref) fetches only the 1:25 000
sheets that meet the region (57 sheets, 550 MB for the default region; the whole of Switzerland is 1.9 GB). Each
measurement has a dip direction and a dip, one of the [`PLANE_KINDS`](@ref), and for bedding whether the layers are
normal or overturned. [`plane_vectors`](@ref) gives the pole and the down-dip direction in model coordinates; in
ParaView a *Glyph* filter with a disc oriented by `Pole` draws the planes.

- GeoCover's `AZIMUTH` is the **dip direction**, not the strike: where the topographic slope equals the dip, slopes face
  the `AZIMUTH` direction far more often than chance and are least often at 90° from it.
- In the default region: 13 709 measurements, of which 9 871 bedding (674 overturned), 3 735 schistosity, 52 bedding or
  schistosity, 47 faults and 4 dykes.
- The measurements are where the rock crops out and where geologists went: dense on the valley sides, sparse on the
  glaciers and in the crystalline nappes, and biased towards exposed layer surfaces. Three sheets of the region have
  none at all (Mürren, Finsteraarhorn, Ulrichen: most of the Aar massif and the Goms).

The planes are not used to build the model: the units of the tectonic map and of Morcles come without orientations.

![Bedding and schistosity](figures/structures/planes.jpg)

The figure is made by `figures/structures/make_figure.jl`.

## Nappe de Morcles

### On the rectilinear grid

**Nappe de Morcles** (Thornton et al. 2018): the 18 formations of the 50 m voxel model, at the surface and in a W–E
section. Below the bedrock surface they replace the regional geology inside this box.

![Nappe de Morcles 3D model](figures/rectilinear/morcles.jpg)

### On the curvilinear mesh

**Morcles.** A W–E section of the Morcles model, sampled on a 2D curvilinear mesh: GMG `curvilinear_grid` with a single
`y`, 50 m columns and 25 m levels from the topography. Compared with the 50 m voxels, the mesh follows the relief
instead of making steps.

![Morcles](figures/curvilinear/morcles.jpg)
