# Seismic subsoil classes

```bash
julia --project=. examples/subsoil_classes.jl      # ~20 s, after an 80 MB download
```

[`subsoil_map`](@ref) rasterises the SIA 261 seismic subsoil classes (A–F) at 50 m on the surface grid, together
with the perimeters of the spectral microzonation studies. Inside those perimeters (Sion, Martigny,
Brig-Visp, Chablais, and in Vaud: Plaine du Rhône, Riviera), the class map has gaps, because the
microzonation replaces it; their maps and design spectra are PDFs and spreadsheets on the
[cantonal page](https://www.vs.ch/web/sdm/cartes-de-sol-de-fondation).
[`write_subsoil_paraview`](@ref) writes `data/output/valais_subsoil.vts`: the surface raised 10 m, with
`SubsoilClass` (1–6 = A–F, NaN where not mapped), `SIA261_revision` (2003/2020) and
`SpectralMicrozonation`. The legend is in `subsoil_legend.csv`. In ParaView, colour by `SubsoilClass`
with an indexed colour map and set NaN Opacity to 0. The classes are indicative (1:25 000): they don't
replace a site study.

## On the rectilinear grid

**Seismic subsoil classes: mapping the surface.** In the Rhône valley, the BAFU map of SIA 261 subsoil classes
contains the 1:25 000 maps of CREALP for the canton of Valais. Draped on the 50 m topography, they give a map of the
ground at the surface:
- rock (A);
- thin soft layers on rock on the slopes (E);
- the deep, soft fill of the valley floor (C, D).

The black outlines are the spectral microzonation studies (Sion, Martigny, Brig-Visp, Chablais); inside them the class
map has gaps. The classes are indicative: they don't replace a site study. On the valley floor they mirror the thick
Quaternary of swissBEDROCK (see [Model](model.md#Interfaces)), which sets phase 1 of the model.

![Seismic subsoil classes draped on the topography](figures/rectilinear/subsoil.jpg)

## On the curvilinear mesh

**Subsoil classes and the Quaternary on the mesh.** The CREALP / BAFU map, and N–S sections across the Rhône valley at
Martigny, Sion and Visp:
- Vs on every level of the mesh;
- the base of the Quaternary (white line);
- the surface class of the map at each section (squares).

![Subsoil](figures/curvilinear/subsoil.jpg)
