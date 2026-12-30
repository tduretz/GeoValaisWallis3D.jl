# Flexural isostatic residual of the Valais: what the swisstopo Bouguer anomaly says once the root that supports the
# topography is accounted for.
#     julia --project=figures -t auto figures/isostasy/make_figure.jl
# (a) Complete Bouguer anomaly (Gravimetric Atlas points, inverse-distance weighting).
# (b) Attraction of the crustal root under the topography of the Alps (SRTM15+, 300 km around the region) for a plate
#     with Te = 30 km (`flexural_root`, `parker_gz`; Δρ = 400 kg/m³ below a reference Moho at 32 km).
# (c) Isostatic residual = (a) − (b).
# (d) Moho depth predicted by the flexure, with the European Moho of Spada et al. (2013) as contours.
# (e) Spada minus flexural Moho depth (positive: the observed Moho is deeper than the flexure predicts).
# (f) Scan of Te: mean and standard deviation of the residual (left axis) and mean Spada − flexural depth (right, red).
# Output: figures/isostasy/isostasy.jpg (and isostasy.png, not committed); 510 pt wide.
using GeoValaisWallis3D, CairoMakie, Statistics, Printf

const FIGDIR = @__DIR__
const R = valais_region()
const PPU = 8
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 9, Axis = (titlefont = :regular, titlesize = 9, xgridvisible = false, ygridvisible = false,
                                 xticklabelsize = 8, yticklabelsize = 8, xlabelsize = 8.5, ylabelsize = 8.5, xticksize = 3,
                                 yticksize = 3, spinewidth = 0.6, xtickwidth = 0.6, ytickwidth = 0.6),
           Colorbar = (labelsize = 8.5, ticklabelsize = 8, size = 7, spinewidth = 0.6, tickwidth = 0.6, ticksize = 3))

const TE = 30.0; const Z0 = 32.0; const DRHO = 400.0
iso = isostatic_residual(R; Te = TE, z0 = Z0, drho = DRHO)
x, y = iso.x, iso.y
ok = isfinite.(iso.residual); m = isfinite.(iso.moho_spada)
@printf("Te = %.0f km: Bouguer mean %.0f mGal, root gravity mean %.0f mGal, residual mean %+.1f, sd %.1f mGal\n",
        TE, mean(iso.bouguer[ok]), mean(iso.groot[ok]), mean(iso.residual[ok]), std(iso.residual[ok]))

# scan of Te on the regional grid (the Bouguer anomaly does not depend on Te)
reg = iso.regional
bilin(A) = [begin
                fx = (xi - reg.x[1]) / (reg.x[2] - reg.x[1]) + 1; fy = (yj - reg.y[1]) / (reg.y[2] - reg.y[1]) + 1
                i0 = floor(Int, fx); j0 = floor(Int, fy); a = fx - i0; b = fy - j0
                (1 - a) * (1 - b) * A[i0, j0] + a * (1 - b) * A[i0 + 1, j0] + (1 - a) * b * A[i0, j0 + 1] + a * b * A[i0 + 1, j0 + 1]
            end for xi in x, yj in y]
TES = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0]
scan = map(TES) do te
    w = flexural_root(reg.topo, reg.x[2] - reg.x[1]; Te = te, drho = DRHO)
    g = bilin(parker_gz(w, reg.x[2] - reg.x[1]; drho = DRHO, z0 = Z0))
    mf = .-(Z0 .+ bilin(w))
    res = iso.bouguer .- g
    (te = te, mean = mean(res[ok]), sd = std(res[ok]), moho_mean = mean((mf .- iso.moho_spada)[m]),
     moho_rms = sqrt(mean(abs2, (mf .- iso.moho_spada)[m])))
end
for s in scan
    @printf("  Te = %4.0f km: residual mean %+6.1f, sd %5.1f mGal | flexural − Spada Moho: mean %+5.1f km, rms %4.1f km\n",
            s.te, s.mean, s.sd, s.moho_mean, s.moho_rms)
end

fig = Figure(size = (510, 330), figure_padding = (2, 6, 2, 2))
const AW = 112; const AH = round(Int, AW * (R.N[2] - R.N[1]) / (R.E[2] - R.E[1]))
lims = (R.E..., R.N...)
gt = GridLayout(fig[1, 1]); gb = GridLayout(fig[2, 1])
function panel!(g, col, title, A, cmap, crange, label; spada = false)
    a = Axis(g[1, 2col - 1], width = AW, height = AH, title = title, xlabel = "E [km]", ylabel = col == 1 ? "N [km]" : "",
             xticks = 2560:40:2680, yticks = 1080:40:1160, yticklabelsvisible = col == 1)
    hm = heatmap!(a, x, y, A, colormap = cmap, colorrange = crange)
    spada && contour!(a, x, y, .-iso.moho_spada, levels = 36:4:56, color = :black, linewidth = 0.6)
    limits!(a, lims...)
    Colorbar(g[1, 2col], hm, label = label, height = AH)
    return a
end
panel!(gt, 1, "(a) Bouguer anomaly", iso.bouguer, :viridis, (-180, -60), "mGal")
panel!(gt, 2, "(b) Root, Tₑ = $(round(Int, TE)) km", iso.groot, :viridis, (-180, -60), "mGal")
panel!(gt, 3, "(c) Isostatic residual", iso.residual, :balance, (-80, 80), "mGal")
panel!(gb, 1, "(d) Moho: flexural; Spada (lines)", .-iso.moho_flex, Reverse(:lajolla), (34, 56), "depth [km]"; spada = true)
panel!(gb, 2, "(e) Spada − flexural depth", iso.moho_flex .- iso.moho_spada, :balance, (-15, 15), "km")
af = Axis(gb[1, 5], width = AW, height = AH, xlabel = "Tₑ [km]", ylabel = "residual [mGal]", title = "(f) Scan of Tₑ", xticks = 0:10:50)
scatterlines!(af, [s.te for s in scan], [s.mean for s in scan], color = :black, markersize = 4, linewidth = 1, label = "mean")
scatterlines!(af, [s.te for s in scan], [s.sd for s in scan], color = :gray50, markersize = 4, linewidth = 1, label = "sd")
ar = Axis(gb[1, 5], width = AW, height = AH, ylabel = "Spada − flexural depth [km]", yaxisposition = :right, ylabelcolor = :firebrick, yticklabelcolor = :firebrick)
hidespines!(ar); hidexdecorations!(ar)
scatterlines!(ar, [s.te for s in scan], [s.moho_mean for s in scan], color = :firebrick, markersize = 4, linewidth = 1)
hlines!(af, [0], color = :black, linewidth = 0.5)
vspan!(af, [20], [40], color = (:gray, 0.15))
axislegend(af, position = :lb, framevisible = false, labelsize = 7, patchsize = (10, 5), rowgap = 0)
for g in (gt, gb), (c, w) in zip(1:5, (4, 18, 4, 18, 4)); c <= size(g)[2] - 1 && colgap!(g, c, w); end
rowgap!(fig.layout, 6)
resize_to_layout!(fig)
save(joinpath(FIGDIR, "isostasy.png"), fig)
run(`magick $(joinpath(FIGDIR, "isostasy.png")) -quality 88 $(joinpath(FIGDIR, "isostasy.jpg"))`)
println("wrote ", joinpath(FIGDIR, "isostasy.jpg"))
