# Population of the Valais at the time of the 1946 Sierre earthquake and today.
#     julia --project=figures figures/population/make_figure.jl
# (a) January 1946: the population of each commune (federal censuses of 1 December 1941 and 1950, interpolated to
#     25 January 1946) spread over its residential buildings built before 1946 (federal building register, GWR), per
#     hectare;
# (b) 2025: the population per hectare of STATPOP (BFS). Circles on 500 m cells, colour and area by density;
# (c, d) close-ups of Sion–Sierre, where the population grew most (42 000 -> 120 000 in E 2588–2608, N 1116–1130);
# (e) the inhabitants on the Quaternary fill along the valley, and the share of the canton living on it.
# The Quaternary fill (swissBEDROCK, thicker than 20 m) is shaded in yellow on the maps.
# Output: figures/population/population.jpg (and population.png, not committed). Laid out at its printed size: 510 pt
# wide, fonts of 8–9 pt, like Figure 1 (figures/sierre1946).
using GeoValaisWallis3D, CairoMakie, Statistics, Printf

const FIGDIR = @__DIR__
const R = valais_region()                                              # the whole canton: the communes and buildings
const DX = 0.1                                                         # the hectare grid of STATPOP
const PPU = 8
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 9, Axis = (titlefont = :regular, xgridvisible = false, ygridvisible = false, xticklabelsize = 8,
                                 yticklabelsize = 8, xlabelsize = 8.5, ylabelsize = 8.5, xticksize = 3, yticksize = 3, spinewidth = 0.6,
                                 xtickwidth = 0.6, ytickwidth = 0.6))

# --------------------------------------------------------------------------------------------------------- settings
const MAPBOX = (E = (2556.0, 2652.0), N = (1098.0, 1142.0))           # the Rhône valley from the lake to Brig
const T_EQ = 1946 + 24.7 / 365                                         # 25 January 1946
const STATPOP_YEAR = 2025
const QMIN = 0.02                                                      # Quaternary fill: thicker than 20 m (km)
const EPI = (lon = 7.40, lat = 46.35)                                  # ECOS-09 epicentre of the Sierre earthquake
const PLACES = [("Monthey", 2562.5, 1122.5), ("Martigny", 2571.5, 1105.5), ("Sion", 2594.0, 1120.0),
                ("Sierre", 2607.0, 1127.0), ("Visp", 2634.5, 1127.0), ("Brig", 2642.0, 1130.0)]
const QCOL = "#e9c46a"
const CMAP = cgrad(:inferno, rev = true)[0.08:0.01:0.92] |> cgrad
const CRANGE = (0.0, log10(300.0))                                     # 1 to 300 inhabitants per hectare

# ---------------------------------------------------------------------------------------------------------- helpers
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
grey(g) = RGBf(0.55 + 0.42g, 0.55 + 0.42g, 0.55 + 0.42g)
mix(a, b, w) = (a = Makie.to_color(a); b = Makie.to_color(b); RGBf((1 - w) * a.r + w * b.r, (1 - w) * a.g + w * b.g, (1 - w) * a.b + w * b.b))
cell(E, x) = round(Int, (E - x[1]) / DX) + 1

# ------------------------------------------------------------------------------------------------------------- data
x, y, topo = fetch_topography(R; dx = DX)
_, _, _, q = fetch_swissbedrock(R; dx = DX)
q = replace(q, NaN => 0.0)
gde = communes_on_grid(x, y)                                           # communes of the census of 2000
C = fetch_census_population()
VS = Set(C.bfs)
t1, t2 = findfirst(==(1941), C.year), findfirst(==(1950), C.year)
w = (T_EQ - C.date[t1]) / (C.date[t2] - C.date[t1])
P46 = Dict(C.bfs[k] => (1 - w) * C.pop[k, t1] + w * C.pop[k, t2] for k in eachindex(C.bfs))

# 1946: the residential buildings of today that were built before 1946, weighted by their dwellings
B = fetch_buildings("VS", R)
old = [B.status[k] == 1004 && 1020 <= B.category[k] <= 1040 &&
       ((B.built[k] > 0 && B.built[k] <= 1945) || (B.built[k] == 0 && 0 < B.last[k] <= 1945)) for k in eachindex(B.E)]
bi = cell.(B.E, Ref(x)); bj = cell.(B.N, Ref(y))
bc = [gde[bi[k], bj[k]] for k in eachindex(bi)]
wsum = Dict{Int,Float64}()
for k in findall(old)
    bc[k] in VS && (wsum[bc[k]] = get(wsum, bc[k], 0.0) + max(B.dwellings[k], 1))
end
pop46 = zeros(length(x), length(y))
for k in findall(old)
    c = bc[k]; c in VS || continue
    pop46[bi[k], bj[k]] += P46[c] * max(B.dwellings[k], 1) / wsum[c]
end
lost = sum(P46[c] for c in C.bfs if !haskey(wsum, c); init = 0.0)
@printf("1946: %.0f inhabitants, %.0f in %d communes without a pre-1946 dwelling in the register; %d buildings\n",
        sum(values(P46)), lost, count(c -> !haskey(wsum, c), C.bfs), count(old))

# 2025: STATPOP, in the communes of the canton
S = fetch_statpop(STATPOP_YEAR, R)
pop25 = zeros(length(x), length(y))
for k in eachindex(S.E)
    i, j = cell(S.E[k], x), cell(S.N[k], y)
    gde[i, j] in VS && (pop25[i, j] += S.pop[k])
end

# statistics of the canton: share on the Quaternary fill, by elevation
onq = q .> QMIN
share(p) = 100 * sum(p[onq]) / sum(p)
@printf("On the Quaternary fill (> %.0f m): 1946 %.0f %% of %.0f, %d %.0f %% of %.0f\n", 1e3QMIN, share(pop46), sum(pop46),
        STATPOP_YEAR, share(pop25), sum(pop25))
inbox(p) = sum(p[(MAPBOX.E[1] .<= x .<= MAPBOX.E[2]), (MAPBOX.N[1] .<= y .<= MAPBOX.N[2])])
@printf("In the map: 1946 %.0f, %d %.0f\n", inbox(pop46), STATPOP_YEAR, inbox(pop25))

# ------------------------------------------------------------------------------------------------------------ figure
# circles on cells of `a` km (aggregated hectares): colour = inhabitants per hectare (mean over the cell), area ∝ the
# same density (diameter = cell size at DREF inhabitants per hectare; between 0.3 and 2 cells)
function circles(p, box, a)
    n = round(Int, a / DX)
    i0 = findall(box.E[1] .<= x .< box.E[2]); j0 = findall(box.N[1] .<= y .< box.N[2])
    E = Float64[]; N = Float64[]; d = Float64[]
    for I in 1:n:length(i0)-n+1, J in 1:n:length(j0)-n+1
        ii = i0[I:I+n-1]; jj = j0[J:J+n-1]
        P = sum(p[ii, jj]); P < 0.5 && continue
        push!(E, mean(x[ii])); push!(N, mean(y[jj])); push!(d, P / n^2)
    end
    o = sortperm(d)
    return E[o], N[o], d[o]
end
const DREF = 12.0
function basemap!(ax, box)
    ib = findall(box.E[1] - 1 .<= x .<= box.E[2] + 1); jb = findall(box.N[1] - 1 .<= y .<= box.N[2] + 1)
    hs = clamp.(hillshade(topo[ib, jb], DX), 0, 1)
    img = [q[ib[i], jb[j]] > QMIN ? mix(grey(hs[i, j]), QCOL, 0.45) : grey(hs[i, j]) for i in eachindex(ib), j in eachindex(jb)]
    image!(ax, (x[ib[1]] - DX / 2, x[ib[end]] + DX / 2), (y[jb[1]] - DX / 2, y[jb[end]] + DX / 2), img; interpolate = false)
end
function popcircles!(ax, p, box, a; k = 1.0)
    E, N, d = circles(p, box, a)
    scatter!(ax, E, N; markersize = k * a .* clamp.(sqrt.(d ./ DREF), 0.3, 2.0), markerspace = :data, color = log10.(max.(d, 1.0)),
             colormap = CMAP, colorrange = CRANGE, strokewidth = 0)
end
label!(ax, places) = for pl in places
    n, e, nn = pl[1:3]; al = length(pl) > 3 ? pl[4] : (:center, :bottom)
    text!(ax, e, nn + 0.6; text = n, fontsize = 8, align = al, color = :black, glowcolor = (:white, 0.85), glowwidth = 1.5)
end
star!(ax, ms) = scatter!(ax, [Eepi], [Nepi]; marker = :star5, markersize = ms, color = :red, strokecolor = :black, strokewidth = 0.6)
Eepi, Nepi = lonlat_to_lv95(EPI.lon, EPI.lat)
const NOFILL_E = 2635.5                                                 # east of it swissBEDROCK has no fill
const ZOOM = (E = (2590.0, 2610.0), N = (1115.0, 1132.4))              # Sion–Sierre: the largest growth
const ZPLACES = [("Sion", 2594.0, 1121.0), ("Sierre", 2607.0, 1127.6), ("Chippis", 2608.6, 1123.3, (:right, :top)),
                 ("Crans-Montana", 2602.5, 1129.8)]

fig = Figure(size = (510, 500), figure_padding = (2, 6, 2, 2))
function overview!(pos, p, title; xlabel = false)
    ax = Axis(pos; aspect = DataAspect(), title = title, titlesize = 9, titlealign = :left, ylabel = "Northing (km)",
              xticks = 2560:20:2660, yticks = 1100:20:1140, xticklabelsvisible = xlabel, limits = (MAPBOX.E..., MAPBOX.N...))
    basemap!(ax, MAPBOX)
    popcircles!(ax, p, MAPBOX, 0.5; k = 1.4)
    lines!(ax, [ZOOM.E[1], ZOOM.E[2], ZOOM.E[2], ZOOM.E[1], ZOOM.E[1]], [ZOOM.N[1], ZOOM.N[1], ZOOM.N[2], ZOOM.N[2], ZOOM.N[1]];
           color = :black, linewidth = 0.9)
    label!(ax, filter(t -> !(ZOOM.E[1] < t[2] < ZOOM.E[2] && ZOOM.N[1] < t[3] < ZOOM.N[2]), PLACES))
    star!(ax, 9)
    return ax
end
function zoom!(pos, p, title; xlabel = false)
    ax = Axis(pos; aspect = DataAspect(), title = title, titlesize = 9, titlealign = :left, xticks = 2590:10:2610,
              yticks = 1115:5:1130, yaxisposition = :right, xticklabelsvisible = xlabel, limits = (ZOOM.E..., ZOOM.N...))
    basemap!(ax, ZOOM)
    sc = popcircles!(ax, p, ZOOM, 0.2)
    label!(ax, ZPLACES)
    star!(ax, 11)
    return ax, sc
end
axa = overview!(fig[1, 1], pop46, "(a) January 1946")
axb = overview!(fig[2, 1], pop25, "(b) $(STATPOP_YEAR)")
axc, sc = zoom!(fig[1, 2], pop46, "(c) Sion–Sierre, 1946")
axd, _ = zoom!(fig[2, 2], pop25, "(d) $(STATPOP_YEAR)"; xlabel = true)

# (e) along the valley: inhabitants on the Quaternary fill per 4 km of easting
eb = MAPBOX.E[1]:4.0:MAPBOX.E[2]
jm = findall(MAPBOX.N[1] .<= y .<= MAPBOX.N[2])
onfill(p) = [sum((p .* onq)[findall(eb[k] .<= x .< eb[k+1]), jm]) for k in 1:length(eb)-1]
f46, f25 = onfill(pop46), onfill(pop25)
ec = (eb[1:end-1] .+ eb[2:end]) ./ 2
axe = Axis(fig[3, 1]; xlabel = "Easting (km)", ylabel = "Inhabitants\n(thousands)", title = "(e) Inhabitants on the Quaternary fill",
           titlesize = 9, titlealign = :left, xticks = 2560:20:2660, limits = (MAPBOX.E..., 0, 24), yticks = 0:5:20)
barplot!(axe, ec, f25 ./ 1e3; width = 3.4, color = (:firebrick, 0.8), label = "$(STATPOP_YEAR)")
barplot!(axe, ec, f46 ./ 1e3; width = 1.8, color = :black, label = "1946")
axislegend(axe; position = :rt, framevisible = false, labelsize = 8, patchsize = (10, 7), padding = 0,
           orientation = :horizontal)
# swissBEDROCK maps no Quaternary fill east of Visp
vspan!(axe, NOFILL_E, MAPBOX.E[2]; color = (:grey, 0.15))
text!(axe, (NOFILL_E + MAPBOX.E[2]) / 2, 0.5; space = :data, align = (:center, :bottom), fontsize = 7.5, color = :grey30,
      text = "no fill\nmapped")
text!(axe, NOFILL_E - 1, 0.66 * 22; align = (:right, :top), fontsize = 8,
      text = @sprintf("Canton on the fill:\n%.0f %% of %.0fk (1946)\n%.0f %% of %.0fk (%d)", share(pop46), sum(pop46) / 1e3,
                      share(pop25), sum(pop25) / 1e3, STATPOP_YEAR))
linkxaxes!(axb, axe)

gl = fig[3, 2] = GridLayout()
Colorbar(gl[1, 1], sc; vertical = false, label = "Inhabitants per hectare", ticks = (log10.([1, 3, 10, 30, 100, 300]),
         ["1", "3", "10", "30", "100", "300"]), height = 7, ticklabelsize = 8, labelsize = 8.5, flipaxis = false)
Label(gl[2, 1], "Circles: cells of 500 m in (a, b),\n200 m in (c, d); area ∝ density"; fontsize = 8, justification = :left,
      halign = :left)
rowgap!(gl, 6)
# the maps fill their cells: widths of the overview (W) and the close-ups sharing the same height
W = 286.0
H = W * diff([MAPBOX.N...])[1] / diff([MAPBOX.E...])[1]
colsize!(fig.layout, 1, Fixed(W)); colsize!(fig.layout, 2, Fixed(H * diff([ZOOM.E...])[1] / diff([ZOOM.N...])[1]))
rowsize!(fig.layout, 1, Fixed(H)); rowsize!(fig.layout, 2, Fixed(H))
rowsize!(fig.layout, 3, Fixed(70)); colgap!(fig.layout, 6); rowgap!(fig.layout, 4)
resize_to_layout!(fig)

save(joinpath(FIGDIR, "population.png"), fig; px_per_unit = PPU)
println("Figure size: ", fig.scene.viewport[].widths)
run(`magick $(joinpath(FIGDIR, "population.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "population.jpg"))`)
println("Wrote ", joinpath(FIGDIR, "population.jpg"))
