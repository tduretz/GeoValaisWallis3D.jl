# The bedding and schistosity measured in the field (swisstopo GeoCover, Geological Atlas of Switzerland 1:25 000).
#     julia --project=figures figures/structures/make_figure.jl
# (a) The measurements over the shaded relief: bedding (blue) and schistosity (red), as dip ticks from each point
#     towards the dip direction, the tick length growing with the dip; overturned bedding in black.
# (b, c) Rose diagrams of the dip directions of bedding and of schistosity (10° bins, area-true).
# (d) Distribution of the dips (10° bins: many dips are recorded in steps of 5° or 10°).
# No measurements on the sheets Mürren, Finsteraarhorn and Ulrichen (Aar massif, Goms).
# Output: figures/structures/planes.jpg (and planes.png, not committed); 510 pt wide.
using GeoValaisWallis3D, CairoMakie, Statistics, Printf

const FIGDIR = @__DIR__
const R = valais_region()
const PPU = 8
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 9, Axis = (titlefont = :regular, titlesize = 9, xgridvisible = false, ygridvisible = false,
                                 xticklabelsize = 8, yticklabelsize = 8, xlabelsize = 8.5, ylabelsize = 8.5, xticksize = 3,
                                 yticksize = 3, spinewidth = 0.6, xtickwidth = 0.6, ytickwidth = 0.6),
           PolarAxis = (titlefont = :regular, titlesize = 9, rticklabelsvisible = false, thetaticklabelsize = 7,
                        spinewidth = 0.6))

const DX = 0.25
x, y, topo = fetch_topography(R; dx = DX)
s = geocover_planes(R)
for k in PLANE_KINDS
    @printf("%-24s %6d\n", k, count(==(k), s.kind))
end
@printf("overturned bedding: %d of %d with known polarity\n", count(==("overturned"), s.polarity),
        count(p -> p != "unknown", s.polarity))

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

const BCOL = RGBf(0.15, 0.35, 0.75); const SCOL = RGBf(0.80, 0.15, 0.15)
fig = Figure(size = (510, 560), figure_padding = (4, 8, 4, 4))
ax = Axis(fig[1, 1:3], aspect = DataAspect(), title = "(a) Bedding (blue) and schistosity (red), GeoCover",
          xlabel = "E [km]", ylabel = "N [km]")
image!(ax, (x[1], x[end]), (y[1], y[end]), HS, colormap = :grays, colorrange = (-0.6, 1.0))
function ticks(sel; L = 1.2)
    e = Float64[]; n = Float64[]
    for k in findall(sel)
        l = L * (0.3 + 0.7 * s.dip[k] / 90)
        append!(e, (s.E[k], s.E[k] + l * sind(s.dipdir[k]), NaN)); append!(n, (s.N[k], s.N[k] + l * cosd(s.dipdir[k]), NaN))
    end
    return e, n
end
bed = s.kind .== "bedding"; sch = s.kind .== "schistosity"; ovt = bed .& (s.polarity .== "overturned")
for (sel, c) in ((bed .& .!ovt, BCOL), (sch, SCOL), (ovt, :black))
    lines!(ax, ticks(sel)..., color = (c, 0.75), linewidth = 0.35)
end
limits!(ax, R.E..., R.N...)
function rose!(pos, sel, c, title)
    pa = PolarAxis(fig[2, pos], title = title, theta_0 = -π / 2, direction = -1, thetaticks = (0:π/2:3π/2, ["N", "E", "S", "W"]))
    edges = 0:10:360
    h = [count((edges[i] .<= s.dipdir[sel] .< edges[i+1])) for i in 1:length(edges)-1]
    r = sqrt.(h ./ maximum(h))                                          # area-true
    for i in eachindex(h)
        th = deg2rad.(range(edges[i], edges[i+1], length = 6))
        poly!(pa, Point2f.([0; th; 0], [0; fill(r[i], 6); 0]), color = (c, 0.8), strokewidth = 0.3, strokecolor = :white)
    end
    rlims!(pa, 0, 1.05)
end
rose!(1, bed, BCOL, "(b) Bedding, dip direction\n(n = $(sum(bed)))")
rose!(2, sch, SCOL, "(c) Schistosity, dip direction\n(n = $(sum(sch)))")
hx = Axis(fig[2, 3], title = "(d) Dip", xlabel = "dip [°]", ylabel = "fraction", xticks = 0:30:90)
for (sel, c) in ((bed, BCOL), (sch, SCOL))
    stephist!(hx, s.dip[sel], bins = 0:10:90, normalization = :probability, color = c, linewidth = 1)
end
rowsize!(fig.layout, 2, Relative(0.3)); colgap!(fig.layout, 6); rowgap!(fig.layout, 6)
save(joinpath(FIGDIR, "planes.png"), fig; px_per_unit = PPU)
run(`magick $(joinpath(FIGDIR, "planes.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "planes.jpg"))`)
println("Wrote ", joinpath(FIGDIR, "planes.jpg"))
