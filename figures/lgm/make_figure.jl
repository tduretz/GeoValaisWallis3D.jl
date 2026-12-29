# The ice surface of the Last Glacial Maximum: the swisstopo map of Bini et al. (2009) and the trimlines of Kelly et al.
# (2004).
#     julia --project=figures figures/lgm/make_figure.jl
# (a) Bini et al. (2009): the ice surface (middle of the 200 m bands) where the ice was more than 100 m thick above the
#     present topography, over the shaded relief; contours every 400 m.
# (b) The surface interpolated from the trimlines (`lgm_surface_kelly`, σ = 4 km, defined within 6 km of a trimline),
#     with the trimlines coloured by their elevation; contours every 100 m.
# (c) The Bini surface around each trimline minus the trimline elevation (see (d)): at 1:500 000 the mapped surface
#     runs over the ridges, so a cell-by-cell difference of the two surfaces is dominated by the summits.
# (d) The Bini surface around each trimline (median of the cells within 3 km where the Bini ice is more than 100 m
#     thick: on the ridges the map follows the topography) against the trimline elevation.
# Output: figures/lgm/lgm.jpg (and lgm.png, not committed); 510 pt wide.
using GeoValaisWallis3D, CairoMakie, Statistics, Printf

const FIGDIR = @__DIR__
const R = valais_region()
const PPU = 8
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 9, Axis = (titlefont = :regular, titlesize = 9, xgridvisible = false, ygridvisible = false,
                                 xticklabelsize = 8, yticklabelsize = 8, xlabelsize = 8.5, ylabelsize = 8.5, xticksize = 3,
                                 yticksize = 3, spinewidth = 0.6, xtickwidth = 0.6, ytickwidth = 0.6),
           Colorbar = (labelsize = 8.5, ticklabelsize = 8, size = 7, spinewidth = 0.6, tickwidth = 0.6, ticksize = 3))

const DX = 0.25
m = lgm_maps(R; dx = DX)
x, y, topo = m.x, m.y, m.topo
t = m.trimlines
thick = (m.bini .- topo) .> 0.1                                         # Bini ice more than 100 m thick

function hillshade(z, dx; az = 315.0, alt = 45.0)
    z = replace(z, NaN => 0.0)
    nx, ny = size(z); gx = similar(z); gy = similar(z)
    for j in 1:ny, i in 1:nx
        gx[i, j] = (z[min(i + 1, nx), j] - z[max(i - 1, 1), j]) / ((min(i + 1, nx) - max(i - 1, 1)) * dx)
        gy[i, j] = (z[i, min(j + 1, ny)] - z[i, max(j - 1, 1)]) / ((min(j + 1, ny) - max(j - 1, 1)) * dx)
    end
    a, e = deg2rad(az), deg2rad(alt)
    lx, ly, lz = cos(e) * sin(a), cos(e) * cos(a), sin(e)
    @. (-gx * lx - gy * ly + lz) / sqrt(gx^2 + gy^2 + 1)
end
HS = clamp.(hillshade(topo, DX), 0, 1)

# the Bini surface around each trimline, and the statistics of the comparison
near = round(Int, 3.0 / DX)
bini_at = map(eachindex(t.z)) do k
    i0 = round(Int, (t.E[k] - x[1]) / DX) + 1; j0 = round(Int, (t.N[k] - y[1]) / DX) + 1
    v = Float64[]
    for j in max(1, j0 - near):min(length(y), j0 + near), i in max(1, i0 - near):min(length(x), i0 + near)
        (hypot(x[i] - t.E[k], y[j] - t.N[k]) <= 3.0 && thick[i, j]) && push!(v, m.bini[i, j])
    end
    length(v) >= 10 ? median(v) : NaN
end
kb = isfinite.(bini_at)
d = 1e3 .* (bini_at[kb] .- t.z[kb])
@printf("%d trimlines with Bini ice around them: Bini − trimline median %+.0f m, RMS %.0f m, ρ = %.2f\n",
        sum(kb), median(d), sqrt(mean(abs2, d)), cor(bini_at[kb], t.z[kb]))
both = isfinite.(m.kelly) .& thick
@printf("cells with both surfaces: Bini − Kelly median %+.0f m (IQR %+.0f to %+.0f m)\n",
        1e3median(m.bini[both] .- m.kelly[both]), 1e3quantile(m.bini[both] .- m.kelly[both], 0.25),
        1e3quantile(m.bini[both] .- m.kelly[both], 0.75))

# ------------------------------------------------------------------------------------------------------------ figure
fig = Figure(size = (510, 400), figure_padding = (4, 8, 4, 4))
lims = (R.E..., R.N...)
function mapaxis(pos, title)
    ax = Axis(fig[pos...], aspect = DataAspect(), title = title, xlabel = "E [km]", ylabel = "N [km]")
    image!(ax, (x[1], x[end]), (y[1], y[end]), HS, colormap = :grays, colorrange = (-0.3, 1.0))
    limits!(ax, lims...)
    return ax
end
a = mapaxis((1, 1), "(a) Bini et al. (2009)")
h = heatmap!(a, x, y, ifelse.(thick, m.bini, NaN), colormap = :Blues, colorrange = (0.8, 3.4), alpha = 0.75)
contour!(a, x, y, ifelse.(thick, m.bini, NaN), levels = 1.0:0.4:3.4, color = (:navy, 0.6), linewidth = 0.4)
b = mapaxis((1, 2), "(b) Kelly et al. (2004) trimlines")
heatmap!(b, x, y, m.kelly, colormap = :Blues, colorrange = (0.8, 3.4), alpha = 0.75)
contour!(b, x, y, m.kelly, levels = 2.2:0.1:3.0, color = (:navy, 0.6), linewidth = 0.4)
scatter!(b, t.E, t.N, color = t.z, colormap = :Blues, colorrange = (0.8, 3.4), marker = :diamond, markersize = 4.5,
         strokewidth = 0.4, strokecolor = :black)
Colorbar(fig[1, 3], h, label = "LGM ice surface [km]")
c = mapaxis((2, 1), "(c) Bini − trimline, at the trimlines")
o = sortperm(abs.(d))
hd = scatter!(c, t.E[kb][o], t.N[kb][o], color = d[o], colormap = :balance, colorrange = (-300, 300), marker = :diamond,
              markersize = 5, strokewidth = 0.3, strokecolor = :black)
Colorbar(fig[2, 3], hd, label = "Bini − trimline [m]")
e = Axis(fig[2, 2], title = "(d) Bini around the trimlines", xlabel = "trimline [km]", ylabel = "Bini [km]", aspect = 1)
ablines!(e, 0, 1, color = :black, linestyle = :dash, linewidth = 0.6)
scatter!(e, t.z[kb], bini_at[kb], color = (:steelblue, 0.7), markersize = 4, strokewidth = 0.3, strokecolor = :black)
limits!(e, 2.0, 3.2, 2.0, 3.2)
colgap!(fig.layout, 6); rowgap!(fig.layout, 6)
save(joinpath(FIGDIR, "lgm.png"), fig; px_per_unit = PPU)
run(`magick $(joinpath(FIGDIR, "lgm.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "lgm.jpg"))`)
println("Wrote ", joinpath(FIGDIR, "lgm.jpg"))
