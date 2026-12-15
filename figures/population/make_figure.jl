# Population of the Valais at the time of the 1946 Sierre earthquake and today.
#     julia --project=figures figures/population/make_figure.jl
# (a) January 1946: the population of each commune (federal censuses of 1 December 1941 and 1950, interpolated to
#     25 January 1946) spread over its residential buildings built before 1946 (federal building register, GWR), per
#     hectare;
# (b) 2025: the population per hectare of STATPOP (BFS);
# (c) population of the canton by elevation, 1946 and 2025, and the share living on the Quaternary fill.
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
zb = 0.3:0.1:2.2                                                       # elevation bins (km)
hist(p) = [sum(p[(topo .>= zb[k]) .& (topo .< zb[k+1])]) for k in 1:length(zb)-1]
h46, h25 = hist(pop46), hist(pop25)
inbox(p) = sum(p[(MAPBOX.E[1] .<= x .<= MAPBOX.E[2]), (MAPBOX.N[1] .<= y .<= MAPBOX.N[2])])
@printf("In the map: 1946 %.0f, %d %.0f\n", inbox(pop46), STATPOP_YEAR, inbox(pop25))

# ------------------------------------------------------------------------------------------------------------ figure
ib = findall(MAPBOX.E[1] .<= x .<= MAPBOX.E[2]); jb = findall(MAPBOX.N[1] .<= y .<= MAPBOX.N[2])
xm, ym = x[ib], y[jb]
hs = clamp.(hillshade(topo[ib, jb], DX), 0, 1)
base = [q[ib[i], jb[j]] > QMIN ? mix(grey(hs[i, j]), QCOL, 0.45) : grey(hs[i, j]) for i in eachindex(ib), j in eachindex(jb)]
lpop(p) = [p[ib[i], jb[j]] >= 0.5 ? log10(max(p[ib[i], jb[j]], 1.0)) : NaN for i in eachindex(ib), j in eachindex(jb)]
Eepi, Nepi = lonlat_to_lv95(EPI.lon, EPI.lat)

fig = Figure(size = (510, 318), figure_padding = (2, 6, 2, 2))
function popmap!(pos, p, title; xlabel = true)
    ax = Axis(pos; aspect = DataAspect(), title = title, titlesize = 9, titlealign = :left, xlabel = xlabel ? "Easting (km)" : "",
              ylabel = "Northing (km)", xticks = 2560:20:2660, yticks = 1100:20:1140, xticklabelsvisible = xlabel,
              limits = (MAPBOX.E..., MAPBOX.N...))
    image!(ax, (xm[1] - DX / 2, xm[end] + DX / 2), (ym[1] - DX / 2, ym[end] + DX / 2), base; interpolate = false)
    hm = heatmap!(ax, xm, ym, lpop(p); colormap = CMAP, colorrange = CRANGE, nan_color = :transparent)
    for (n, e, nn) in PLACES
        text!(ax, e, nn + 1.0; text = n, fontsize = 8, align = (:center, :bottom), color = :black,
              glowcolor = (:white, 0.85), glowwidth = 1.5)
    end
    scatter!(ax, [Eepi], [Nepi]; marker = :star5, markersize = 11, color = :red, strokecolor = :black, strokewidth = 0.6)
    return ax, hm
end
ga = fig[1, 1] = GridLayout()
axa, hm = popmap!(ga[1, 1], pop46, "(a) January 1946"; xlabel = false)
axb, _ = popmap!(ga[2, 1], pop25, "(b) $(STATPOP_YEAR)")
Colorbar(ga[1:2, 2], hm; label = "Inhabitants per hectare", ticks = (log10.([1, 3, 10, 30, 100, 300]), ["1", "3", "10", "30", "100", "300"]),
         width = 7, ticklabelsize = 8, labelsize = 8.5, height = Relative(0.6))
rowgap!(ga, 4); colgap!(ga, 4)

axc = Axis(fig[1, 2]; xlabel = "Inhabitants (thousands)", ylabel = "Elevation (km)", title = "(c) Valais",
           titlesize = 9, titlealign = :left, limits = (0, nothing, zb[1], 1.8), yticks = 0.4:0.2:1.8)
zc = (zb[1:end-1] .+ zb[2:end]) ./ 2
barplot!(axc, zc, h25 ./ 1e3; direction = :x, width = 0.09, color = (:firebrick, 0.75), label = "$(STATPOP_YEAR)")
barplot!(axc, zc, h46 ./ 1e3; direction = :x, width = 0.05, color = :black, label = "1946")
axislegend(axc; position = :rb, framevisible = false, labelsize = 8, patchsize = (10, 8), padding = 2)
text!(axc, 0.97, 0.55; space = :relative, align = (:right, :bottom), fontsize = 8,
      text = @sprintf("On the Quaternary\nfill: %.0f %% (1946),\n%.0f %% (%d)\n\nTotal: %.0fk → %.0fk", share(pop46),
                      share(pop25), STATPOP_YEAR, sum(pop46) / 1e3, sum(pop25) / 1e3))
colsize!(fig.layout, 2, Fixed(95)); colgap!(fig.layout, 8)
resize_to_layout!(fig)

save(joinpath(FIGDIR, "population.png"), fig; px_per_unit = PPU)
run(`magick $(joinpath(FIGDIR, "population.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "population.jpg"))`)
println("Wrote ", joinpath(FIGDIR, "population.jpg"))
