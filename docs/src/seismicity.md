# Seismicity

```julia
S = fetch_seismicity()             # SED catalogue in the region: time, E, N, z = -depth, depth, mag, magtype, name, type
F = fetch_focal_mechanisms()       # nodal planes, P and T axes, style (SS, NF, TF, ...): Truttmann et al. (2023)
pt_axes(53, 77, 159)               # P and T axes of a double couple; beachball(strike, dip, rake) for plotting
M = fetch_macroseismic()           # ECOS-09 intensities of an event (default: Sierre, 25 January 1946): place, E, N, intensity
```

- **Catalogue:** 16 529 earthquakes in the region since 1524, 60 of M ≥ 4. The largest is the 1855 Stalden–Visp
  earthquake (Mw 6.2), followed by Aigle 1584 (Mw 5.9), Sierre 1946 (Mw 5.8, the 25 January 1946 Valais earthquake) and
  Ardon 1524 (Mw 5.8). Since 1975, 95 % of the hypocentres are shallower than 9 km (median 4 km). The depths are below
  sea level. 73 events since 1975 (0.5 %) lie above the topography at their epicentre, up to 3.9 km: [`fetch_seismicity`](@ref)
  puts them at the surface (`clamp_to_surface = true`) and flags them in `above_surface`; `depth` keeps the reported
  value. In the figures, hypocentres projected onto a section are not drawn above its terrain. `eventtype = nothing`
  keeps quarry blasts, explosions, landslides and ice quakes.
- **Focal mechanisms:** the SED's event service does not deliver focal mechanisms, and its compilation is not openly
  available as a file. [`fetch_focal_mechanisms`](@ref) reads the published data of Truttmann et al. (2023).
  `read_focal_mechanisms(files...)` reads any file in the same SED format, e.g. a larger SED compilation.
- **In the model:** of the hypocentres since 1975 in the region, 64 % lie in the upper crust and 36 % in the consolidated
  sediments of the curvilinear model (SED depths, z = −depth). The figure is below.

## Hypocentres in the model

**Seismicity.** The SED catalogue (since 1975 by depth; historical events of Mw ≥ 4.5 as stars), the St-Léonard and
Anzère sequences north of Sion with the relocations and focal mechanisms of Truttmann et al. (2023), and the hypocentres
within 10 km of section A–A' on the model. Of the hypocentres since 1975, 64 % lie in the upper crust and 36 % in the
consolidated sediments; the bands at fixed depths (e.g. 1, 2, 10 km) are events whose depth the SED could not resolve.

![Seismicity](figures/curvilinear/seismicity.jpg)

## The 1946 Sierre earthquake

[`fetch_macroseismic`](@ref) reads the macroseismic intensities that the Earthquake Catalogue of Switzerland ECOS-09
(Fäh et al. 2011) assigns to the places that felt a historical earthquake. For the Sierre earthquake of 25 January 1946
(Mw 5.8, ECOS-09 event −30036) these are 243 places, from II to VIII. VIII was reached in Sierre, Chippis and Pra
Combère. The figure, made by `figures/sierre1946/make_figure.jl`, shows:

- (a) the intensities with the SED seismicity, the main shock and the Quaternary fill;
- (b) the Rhône valley between Sion and Sierre in 3D, with the sediment fill under the steep relief (vertical
  exaggeration ×2);
- (c) the whole model on its curvilinear mesh, with the European Moho and the Adriatic mantle wedge.

![The 1946 Sierre earthquake and its setting](figures/sierre1946/figure1.jpg)

## See also

See also the seismic subsoil classes ([Seismic subsoil classes](subsoil.md)) and the earthquake dossier of the canton
of Valais ([vs.ch/web/seismes](https://www.vs.ch/web/seismes/), in French).
