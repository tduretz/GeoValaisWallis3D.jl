# The synthetic Quaternary fill of the Rhône valley east of Visp, where swissBEDROCK has no data.
#     julia --project=figures figures/synthetic_fill/make_figure.jl
# (a) map of the fill thickness: swissBEDROCK (data) and the synthetic fill (phase 9) east of its end at E 2634.3 km;
# (b) the thickness along the valley (maximum across it), data and synthetic.
# Output: figures/synthetic_fill/synthetic_fill.jpg
using GeoValaisWallis3D, CairoMakie, Statistics, Printf

const FIGDIR = @__DIR__
CairoMakie.activate!(type = "png", px_per_unit = 4)
set_theme!(fontsize = 11, Axis = (titlefont = :regular, xgridvisible = false, ygridvisible = false, titlealign = :left))

const BOX = ValaisRegion(E = (2614.0, 2652.0), N = (1120.0, 1136.0))
const DX = 0.05
x, y, topo = fetch_topography(BOX; dx = DX)
_, _, _, q = fetch_swissbedrock(BOX; dx = DX); q = replace(q, NaN => 0.0)
s = synthetic_quaternary_fill(x, y)
syn = s .> q
@printf("Synthetic fill: %d cells of 50 m (%.1f km²), thickness max %.0f m, mean %.0f m; E %.1f–%.1f km\n", count(syn),
        count(syn) * DX^2, 1e3maximum(s), 1e3mean(s[syn]), minimum(x[i] for i in axes(s, 1) if any(syn[i, :])),
        maximum(x[i] for i in axes(s, 1) if any(syn[i, :])))

function hillshade(z, dx)
    nx, ny = size(z); g = zeros(nx, ny)
    for j in 2:ny-1, i in 2:nx-1
        gx = (z[i+1, j] - z[i-1, j]) / (2dx); gy = (z[i, j+1] - z[i, j-1]) / (2dx)
        g[i, j] = clamp((gx * sind(45) * cosd(45) - gy * cosd(45) * cosd(45) + sind(45)) / sqrt(gx^2 + gy^2 + 1), 0, 1)
    end
    g
end
hs = hillshade(topo, DX)

fig = Figure(size = (1100, 640))
ax = Axis(fig[1, 1]; aspect = DataAspect(), title = "(a) Quaternary fill thickness: swissBEDROCK (data) and synthetic (phase 9)",
          xlabel = "Easting (km)", ylabel = "Northing (km)", limits = (BOX.E..., BOX.N...))
image!(ax, (x[1], x[end]), (y[1], y[end]), [RGBf(0.5 + 0.45g, 0.5 + 0.45g, 0.5 + 0.45g) for g in hs]; interpolate = false)
cm = cgrad(:YlOrBr)
hd = heatmap!(ax, x, y, ifelse.(q .> 0, 1e3q, NaN); colormap = cm, colorrange = (0, 500), nan_color = :transparent)
heatmap!(ax, x, y, ifelse.(syn, 1e3s, NaN); colormap = cgrad(:PuRd), colorrange = (0, 500), nan_color = :transparent)
vlines!(ax, [2634.3]; color = :black, linestyle = :dash, linewidth = 1)
text!(ax, 2634.5, 1134.8; text = "end of swissBEDROCK", align = (:left, :top), fontsize = 10)
for (n, e, nn) in (("Visp", 2634.5, 1127.0), ("Brig", 2642.0, 1130.0), ("Leuk", 2614.5, 1129.0))
    text!(ax, e, nn + 0.4; text = n, align = (:center, :bottom), fontsize = 11, glowcolor = (:white, 0.8), glowwidth = 1.5)
end
Colorbar(fig[1, 2], hd; label = "swissBEDROCK (m)", height = Relative(0.8))
Colorbar(fig[1, 3], colormap = cgrad(:PuRd), colorrange = (0, 500), label = "Synthetic (m)", height = Relative(0.8))

ax2 = Axis(fig[2, 1]; title = "(b) Maximum thickness across the valley", xlabel = "Easting (km)", ylabel = "Thickness (m)",
           limits = (BOX.E..., 0, 550))
lines!(ax2, x, vec(maximum(1e3q, dims = 2)); color = :darkorange3, label = "swissBEDROCK")
lines!(ax2, x, vec(maximum(1e3 .* s .* syn, dims = 2)); color = :mediumvioletred, label = "synthetic (phase 9)")
vlines!(ax2, [2634.3]; color = :black, linestyle = :dash, linewidth = 1)
axislegend(ax2; position = :lt, framevisible = false)
rowsize!(fig.layout, 2, Relative(0.3))
linkxaxes!(ax, ax2)
save(joinpath(FIGDIR, "synthetic_fill.png"), fig)
run(`magick $(joinpath(FIGDIR, "synthetic_fill.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "synthetic_fill.jpg"))`)
rm(joinpath(FIGDIR, "synthetic_fill.png"))
println("Wrote ", joinpath(FIGDIR, "synthetic_fill.jpg"))
