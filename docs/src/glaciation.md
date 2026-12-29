# LGM ice

```julia
m = lgm_maps(; dx = 0.25)        # topography, LGM ice surfaces of Bini et al. (2009) and of the Kelly et al. (2004)
                                 # trimlines, LGM ice thickness above the present topography
write_lgm_paraview(m)            # valais_lgm.vts, valais_lgm_ice.vts, valais_trimlines.vtu
t = read_trimlines_kelly2004()   # the 175 trimlines (shipped with the package)
```

Two descriptions of the ice surface of the Last Glacial Maximum (LGM, about 24 ka):

- **Bini et al. (2009)**, the swisstopo map *Die Schweiz während des letzteiszeitlichen Maximums (LGM)* 1:500 000: a
  compilation of moraines, erratics and trimlines over all of Switzerland, with the ice surface in 200 m bands
  ([`download_lgm_bini`](@ref), [`lgm_bini_on_grid`](@ref); the middle of each band).
- **Kelly, Buoncristiani & Schlüchter (2004)**: 175 trimlines mapped in the field in the western Swiss Alps and the
  neighbouring Mont Blanc and Aosta regions (their Table 1, transcribed in `assets/kelly2004_trimlines.csv`). A trimline
  separates glacially polished bedrock below from frost-shattered bedrock above, and marks the surface of the active
  ice within a few tens of metres. [`lgm_surface_kelly`](@ref) interpolates them with a Gaussian weight (σ = 4 km)
  wherever a trimline lies within 6 km.

**How they compare** (figure, panels c and d). Around each trimline, the Bini surface (the median of the cells within
3 km where the mapped ice is more than 100 m thick) correlates with the trimline elevation (0.85) but lies a median 80 m
below it, by up to 200–300 m in the Randa, Chanrion and Mont Vélan areas; the RMS difference is 130 m. Predicted from the
other trimlines (leave-one-out), the trimline surface is off by 109 m RMS (median 70 m). The map is generalised: on high
ground the mapped ice reaches the ridges, and next to high firn basins it can lie several hundred metres above the
trimlines of the valley glaciers (upper Val de Bagnes: Bini about 3300 m, trimlines 2700–2900 m).

**Coverage.** The trimlines are preserved on massive crystalline rock, in the Pennine Alps south of the Rhône, the
Aletsch region and the Mont Blanc massif. There are none on the limestones of the Helvetic nappes north of the Rhône,
where only the Bini map is available.

**Thickness.** `thick_bini` and `thick_kelly` are the height of the ice surface above the present topography, which
includes the glaciers and the Quaternary fill of the valleys. For the ice above the bedrock, subtract the bedrock
elevation of [`fetch_swissbedrock`](@ref) instead; in the Rhône valley the difference reaches several hundred metres.

![LGM ice surface](figures/lgm/lgm.jpg)

The figure is made by `figures/lgm/make_figure.jl`.
