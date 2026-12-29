# A plain tectonic sketch of the Valais: where the units come from, the direction of shortening, the faults and their
# kinematics where they are known.
#     julia --project=figures figures/tectonics/make_simple_map.jl
# Units (swisstopo Tectonic Map 1:500 000, `tectonic_map_on_grid`) grouped by palaeogeographic origin:
#   European margin   Helvetic (with the external massifs), Lepontic, the Molasse;
#   Valaisan units    Lower Penninic (Sion–Courmayeur zone and its Prealpine flysch);
#   Briançonnais      Middle Penninic (Siviez-Mischabel, Mont Fort, Monte Rosa as mapped by swisstopo, Préalpes Médianes);
#   Piemont–Liguria   Upper Penninic (Tsaté, Zermatt–Saas; the Simme/Gets/Dranses/Sarine nappes of the Prealps);
#   Adria             "Salassic" (Dent Blanche, Mont Mary, Sesia) and South Alpine.
# The Quaternary fill thicker than 20 m (swissBEDROCK, and the synthetic fill of the Rhône valley downstream of its
# end) is drawn as Quaternary: the tectonic map continues the bedrock units under the valley floors.
# Faults: the lines of kind "Fault" and "Major fault" (`fault_traces`); the map gives no kinematics. Kinematics drawn:
#   Rhône fault, dextral strike-slip (Hubbard & Mancktelow 1992; Steck 1984);
#   Simplon fault, low-angle normal fault, top to the SW (Mancktelow 1985, 1992; Grosjean et al. 2004);
#   present-day: the focal mechanisms of the largest events of the St-Léonard (2016, ML 3.2) and Anzère (2019, ML 3.3)
#   sequences (Truttmann et al. 2023), lower hemisphere, compressional quadrants black.
# Shortening: the Alpine shortening taken normal to the mean trend of the thrusts (nappe contacts) of the canton; the
# present-day P axis is the mean of the P axes of the 28 focal mechanisms of Truttmann et al. (2023).
# Historical earthquakes (SED catalogue, ECOS-09 before 1975): Mw ≥ 5.5, one main shock per sequence, red stars sized
# by Mw, labelled with the year.
# Outside the canton the map is greyed out, and so are the Prealps klippen (Chablais, Romandes; Préalpes Médianes,
# Brèche, Simme, Gets, Dranses, Sarine, Niesen, Gurnigel, Voirons, Stockhorn), which float on the European margin.
# The two shortening directions are drawn as pairs of arrows on the canton's centroid, their heads at its boundary.
# Output: figures/tectonics/simple_map.jpg (and simple_map.png, not committed); 510 pt wide, fonts of 8–9 pt.
using GeoValaisWallis3D, CairoMakie, Statistics, Printf

const FIGDIR = @__DIR__
const R = valais_region()
const PPU = 8
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 9, Axis = (titlefont = :regular, xgridvisible = false, ygridvisible = false, xticklabelsize = 8,
                                 yticklabelsize = 8, xlabelsize = 8.5, ylabelsize = 8.5, xticksize = 3, yticksize = 3, spinewidth = 0.6,
                                 xtickwidth = 0.6, ytickwidth = 0.6))

# --------------------------------------------------------------------------------------------------------- settings
const DX = 0.25
const GROUPS = [("European margin", "#9db9d8"), ("Valaisan units", "#a9d6c4"), ("Briançonnais", "#f0d27c"),
                ("Piemont–Liguria ocean", "#5fae9c"), ("Adria", "#e3876a")]
function group(l1, l2)
    l1 in ("Helvetic", "Lepontic", "Detached North Alpine Foreland") && return 1
    l2 == "Lower Penninic" && return 2
    l2 == "Middle Penninic" && return 3
    l2 == "Upper Penninic" && return 4
    l1 in ("Salassic", "South Alpine") && return 5
    return 0
end
const KLIPPEN = Set(["Préalpes Médianes Nappe", "Breccia Nappe", "Simme Nappe", "Gets Nappe", "Dranses Nappe", "Sarine Nappe",
                     "Niesen Nappe", "Gurnigel Nappe", "Voirons Nappe", "Stockhorn Nappe", "Zone Submédiane",
                     "Préalpes Médianes Plastiques", "Préalpes Médianes Rigides"])   # the most specific unit names
const KCOL = "#c8c2b8"                                                 # the Prealps klippen
const PLACES = [("Martigny", 2571.5, 1105.5), ("Sion", 2594.0, 1120.0), ("Sierre", 2607.0, 1127.0),
                ("Visp", 2634.5, 1127.0), ("Brig", 2642.0, 1130.0), ("Zermatt", 2624.5, 1096.5), ("Monthey", 2562.5, 1122.5)]

# ------------------------------------------------------------------------------------------------------------- data
x, y, topo = fetch_topography(R; dx = DX)
T = tectonic_map_on_grid(x, y)
G = [T.level1[I] == 0 ? 0 : T.names_unit[T.unit[I]] in KLIPPEN ? 6 :
     group(T.names1[T.level1[I]], T.names2[T.level2[I]]) for I in CartesianIndices(T.level1)]
# the Quaternary fill (swissBEDROCK, and the synthetic fill where it ends) thicker than QMIN is drawn as Quaternary
const QMIN = 0.02
q = replace(fetch_swissbedrock(R; dx = DX)[4], NaN => 0.0)
q = max.(q, replace(synthetic_quaternary_fill(x, y), NaN => 0.0))
G[q .> QMIN] .= 0
VS = Set(fetch_census_population().bfs)                                # the communes of the Valais
canton = [g in VS for g in communes_on_grid(x, y)]
F = fault_traces(R)
FM = fetch_focal_mechanisms(R)
# historical earthquakes: before 1975, Mw >= HMIN, the main shock of each sequence (largest within 1 year and 20 km)
const HMIN = 5.5
SQ = fetch_seismicity(R)
yr(k) = parse(Int, SQ.time[k][1:4])
hk = sort(findall((SQ.time .< "1975") .& (SQ.mag .>= HMIN)), by = k -> -SQ.mag[k])
HQ = Int[]
for k in hk
    any(abs(yr(k) - yr(j)) <= 1 && hypot(SQ.E[k] - SQ.E[j], SQ.N[k] - SQ.N[j]) < 20 for j in HQ) || push!(HQ, k)
end
for k in HQ; @printf("historical: %s Mw %.1f at %.1f, %.1f\n", SQ.time[k][1:10], SQ.mag[k], SQ.E[k], SQ.N[k]); end

function axialmean(az, w)
    c, s = sum(w .* cosd.(2az)), sum(w .* sind.(2az))
    return mod(atand(s, c) / 2, 180.0)
end
# the mean trend of the thrusts of the canton, and the shortening normal to it
inc(e, n) = (i = round(Int, (e - x[1]) / DX) + 1; j = round(Int, (n - y[1]) / DX) + 1;
             1 <= i <= length(x) && 1 <= j <= length(y) && canton[i, j])
az = Float64[]; L = Float64[]
for k in findall(F.kind .== "Thrust fault"), i in 1:length(F.E[k])-1
    de, dn = F.E[k][i+1] - F.E[k][i], F.N[k][i+1] - F.N[k][i]
    inc(F.E[k][i] + de / 2, F.N[k][i] + dn / 2) || continue
    push!(az, mod(atand(de, dn), 180)); push!(L, hypot(de, dn))
end
trend = axialmean(az, L)
short = mod(trend + 90, 180)                                           # azimuth of the shortening (axial)
pmean = axialmean(FM.p_azimuth, ones(length(FM.p_azimuth)))
@printf("Mean thrust trend N%03.0f°E -> shortening N%03.0f°E; present-day mean P axis N%03.0f°E (%d events)\n",
        trend, short, pmean, length(FM.p_azimuth))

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
HS = clamp.(hillshade(topo, DX), 0, 1)
COLS = [[parse(RGBf, c) for (_, c) in GROUPS]; parse(RGBf, KCOL)]
shade(c::RGBf, g) = (f = 0.62 + 0.38g; RGBf(f * c.r, f * c.g, f * c.b))
# outside the canton: the colours washed out towards light grey
wash(c::RGBf) = (l = 0.3 * (c.r + c.g + c.b) / 3 + 0.62; RGBf(0.15c.r + 0.85l, 0.15c.g + 0.85l, 0.15c.b + 0.85l))
img = [(c = G[I] == 0 ? RGBf(0.93, 0.93, 0.93) : COLS[G[I]]; shade(canton[I] ? c : wash(c), HS[I])) for I in CartesianIndices(G)]
# the traces of `mask` as NaN-separated polylines, keeping the segments inside (`inside = true`) or outside the canton
function polylines(mask; inside = true)
    e = Float64[]; n = Float64[]
    for k in findall(mask), i in 1:length(F.E[k])-1
        inc((F.E[k][i] + F.E[k][i+1]) / 2, (F.N[k][i] + F.N[k][i+1]) / 2) == inside || continue
        append!(e, (F.E[k][i], F.E[k][i+1], NaN)); append!(n, (F.N[k][i], F.N[k][i+1], NaN))
    end
    return e, n
end
# a pair of arrows of azimuth `a` pointing at each other across the canton: on the line through (e, n), their heads
# just outside the canton boundary; `shift` moves and `gap` sets the gap to the boundary of the
# NW (first) and SE (second) arrow; returns the tails
function shortening!(ax, e0, n0, a; len = 10.0, gap = (1.5, 1.5), color = :black, lw = 3.0, head = 3.0,
                     shift = ((0.0, 0.0), (0.0, 0.0)), clear = 4.0)
    u = (sind(a), cosd(a)); v = (u[2], -u[1])
    tails = Point2f[]
    for (s, sh, g) in zip((-1, 1), shift, gap)
        e, n = e0 + sh[1], n0 + sh[2]
        d = 0.0
        # the canton boundary: the line stays outside the canton for the next `clear` km
        out(d) = !any(inc(e + s * t * u[1], n + s * t * u[2]) for t in d:0.25:d+clear)
        while !out(d) || d < 3; d += 0.25; end
        tipp = (e + s * (d + g) * u[1], n + s * (d + g) * u[2])
        tail = (tipp[1] + s * len * u[1], tipp[2] + s * len * u[2])
        base = (tipp[1] + s * head * u[1], tipp[2] + s * head * u[2])
        lines!(ax, [tail[1], base[1]], [tail[2], base[2]]; color, linewidth = lw)
        poly!(ax, Point2f[tipp, (base[1] + 0.45head * v[1], base[2] + 0.45head * v[2]),
                          (base[1] - 0.45head * v[1], base[2] - 0.45head * v[2])]; color)
        push!(tails, Point2f(tail...))
    end
    return tails
end
# a pair of half-arrows for a strike-slip fault of azimuth `a` at (e, n); dextral: the block to the right of the
# azimuth moves backwards
function strikeslip!(ax, e, n, a; dextral = true, len = 4.5, off = 1.7)
    u = (sind(a), cosd(a)); v = (u[2], -u[1])                         # v: to the right of the azimuth
    for s in (-1, 1)                                                   # s = 1: the right block
        d = (dextral ? -s : s)
        p0 = Point2f(e + s * off * v[1] - d * len / 2 * u[1], n + s * off * v[2] - d * len / 2 * u[2])
        arrows2d!(ax, [p0], [Vec2f(d * len * u[1], d * len * u[2])]; color = :black, shaftwidth = 1.3, tiplength = 6,
                  tipwidth = 6)
    end
end

# ------------------------------------------------------------------------------------------------------------ figure
fig = Figure(size = (510, 420), figure_padding = (2, 6, 2, 2))
ax = Axis(fig[1, 1]; aspect = DataAspect(), limits = (R.E..., R.N...), xticks = 2560:20:2680, yticks = 1080:20:1160,
          xlabel = "Easting (km)", ylabel = "Northing (km)")
image!(ax, (x[1] - DX / 2, x[end] + DX / 2), (y[1] - DX / 2, y[end] + DX / 2), img; interpolate = false)
contour!(ax, x, y, Float64.(canton); levels = [0.5], color = :black, linewidth = 1.0)
for (inside, col) in ((false, :grey55), (true, :black))
    lines!(ax, polylines(F.kind .== "Fault"; inside)...; color = col, linewidth = 0.55)
    lines!(ax, polylines(F.kind .== "Major fault"; inside)...; color = col, linewidth = 1.8)
end
for (n, e, nn) in PLACES
    scatter!(ax, [e], [nn]; markersize = 3.5, color = :white, strokecolor = :black, strokewidth = 0.6)
    text!(ax, e, nn - 0.8; text = n, fontsize = 7.5, align = (:center, :top), color = :black, glowcolor = (:white, 0.85),
          glowwidth = 1.5)
end

# known kinematics: the Rhône fault (dextral) and the Simplon fault (normal, top to the SW)
# on the trace of the Rhône fault (west of Visp), at two eastings, with the local azimuth over ±2 km
rv = sort([(F.E[k][i], F.N[k][i]) for k in findall(F.name .== "Rhône-Simplon Fault") for i in eachindex(F.E[k]) if F.E[k][i] < 2630])
function rn(e0)                                                        # the northing of the trace at e0
    j = clamp(searchsortedfirst(first.(rv), e0), 2, length(rv))
    (e1, n1), (e2, n2) = rv[j-1], rv[j]
    return n1 + (e0 - e1) / (e2 - e1) * (n2 - n1)
end
for e0 in (2583.0, 2621.0)
    strikeslip!(ax, e0, rn(e0), atand(4.0, rn(e0 + 2) - rn(e0 - 2)))
end
text!(ax, 2621.0, 1131.5; text = "Rhône fault\n(dextral)", fontsize = 7.5, align = (:center, :bottom), font = :italic,
      glowcolor = (:white, 0.85), glowwidth = 1.5)
# the Simplon fault: ticks on the hanging wall (SW side) every 1.5 km along its SE-trending trace (the map splits it into
# many short pieces: the ticks are placed along each trace's length)
for k in findall(F.kind .== "Major fault")
    e, n = F.E[k], F.N[k]; t = 0.75                                    # the next tick, distance along the trace
    c = 0.0
    for i in 1:length(e)-1
        Ls = hypot(e[i+1] - e[i], n[i+1] - n[i]); Ls > 0 || continue
        a = mod(atand(e[i+1] - e[i], n[i+1] - n[i]), 180)
        while t <= c + Ls
            pe = e[i] + (t - c) / Ls * (e[i+1] - e[i]); pn = n[i] + (t - c) / Ls * (n[i+1] - n[i])
            if 2636 < pe < 2668 && 1104 < pn < 1123 && 100 < a < 175
                w = (cosd(a), -sind(a)); w = w[1] + w[2] > 0 ? (-w[1], -w[2]) : w   # unit normal to the SW
                lines!(ax, [pe, pe + 1.6w[1]], [pn, pn + 1.6w[2]]; color = inc(pe, pn) ? :black : :grey55, linewidth = 1.4)
            end
            t += 1.5
        end
        c += Ls
    end
end
text!(ax, 2654.0, 1114.5; text = "Simplon fault\n(normal, top-SW)", fontsize = 7.5, align = (:left, :bottom), font = :italic,
      glowcolor = (:white, 0.85), glowwidth = 1.5)

# present-day kinematics: the largest event of each sequence, drawn north of the valley with a leader
const RB = 4.5                                                         # radius of the focal mechanisms (km)
for (loc, pos) in (("Anzere", (2606.0, 1153.0)), ("St-Leonard", (2627.0, 1153.0)))
    m = findall(FM.locality .== loc); k = m[argmax(FM.mag[m])]
    s, d, r = FM.active[k] == 2 ? (FM.strike2[k], FM.dip2[k], FM.rake2[k]) : (FM.strike1[k], FM.dip1[k], FM.rake1[k])
    bx, by, pol = beachball(s, d, r; n = 121)
    lines!(ax, [FM.E[k], pos[1]], [FM.N[k], pos[2] - RB]; color = :black, linewidth = 0.6)
    scatter!(ax, [FM.E[k]], [FM.N[k]]; marker = :star5, markersize = 7, color = :black)
    poly!(ax, Point2f.(pos[1] .+ RB .* cosd.(0:3:360), pos[2] .+ RB .* sind.(0:3:360)); color = :white)
    heatmap!(ax, pos[1] .+ RB .* bx, pos[2] .+ RB .* by, pol; colormap = [:white, :black], colorrange = (0, 1))
    lines!(ax, pos[1] .+ RB .* cosd.(0:3:360), pos[2] .+ RB .* sind.(0:3:360); color = :black, linewidth = 0.6)
    text!(ax, pos[1], pos[2] + RB + 0.6; fontsize = 7, align = (:center, :bottom), glowcolor = (:white, 0.85), glowwidth = 1.5,
          text = @sprintf("%s\n%s, ML %.1f", replace(loc, "Anzere" => "Anzère", "St-Leonard" => "St-Léonard"), FM.time[k][1:4],
                          FM.mag[k]))
end
text!(ax, 2616.5, 1167.5; text = "today: dextral strike-slip", fontsize = 7, font = :italic, align = (:center, :center),
      glowcolor = (:white, 0.85), glowwidth = 1.5)

# shortening across the canton, through its centroid: Alpine (normal to the nappe trend; offset to the NE) and present
# day (P axes; offset to the SW)
ic = findall(canton); C = (mean(x[I[1]] for I in ic), mean(y[I[2]] for I in ic))
nrm(a) = (sind(a + 90), cosd(a + 90))                                  # to the NE of a NW–SE line
o = nrm(short); tA = shortening!(ax, C[1] + 4o[1], C[2] + 4o[2], short; shift = ((0.0, 2.0), (0.0, 0.0)), gap = (3.0, 1.5))
o = nrm(pmean); tP = shortening!(ax, C[1] - 4o[1], C[2] - 4o[2], pmean; color = :grey35, lw = 2.2, head = 2.6, len = 8.0)
text!(ax, tA[2][1] + 1.0, tA[2][2] - 0.5; text = @sprintf("Alpine shortening\nN%03.0f°E", short), fontsize = 7.5,
      align = (:left, :top), glowcolor = (:white, 0.85), glowwidth = 1.5)
text!(ax, tP[1][1] - 3.0, tP[1][2] + 3.0; text = @sprintf("present-day P axis\nN%03.0f°E", pmean), fontsize = 7.5,
      align = (:right, :bottom), color = :grey25, glowcolor = (:white, 0.85), glowwidth = 1.5)
text!(ax, 2667.0, 1097.0; text = "ADRIA", fontsize = 9, font = :bold, align = (:center, :center), color = :grey15)
text!(ax, 2652.0, 1166.0; text = "EUROPE", fontsize = 9, font = :bold, align = (:center, :center), color = :grey15)

# historical earthquakes, label = year (offsets in points, to keep clear of the other symbols)
const HOFF = Dict(1524 => ((-5, -3), (:right, :top)), 1584 => ((0, 6), (:center, :bottom)), 1755 => ((5, 2), (:left, :bottom)),
                  1855 => ((5, -3), (:left, :top)), 1905 => ((0, 6), (:center, :bottom)), 1946 => ((-5, 3), (:right, :bottom)))
for k in HQ
    scatter!(ax, [SQ.E[k]], [SQ.N[k]]; marker = :star5, markersize = 7 + 8 * (SQ.mag[k] - 5), color = :red, strokecolor = :black,
             strokewidth = 0.6)
    off, al = get(HOFF, yr(k), ((5, 2), (:left, :bottom)))
    text!(ax, SQ.E[k], SQ.N[k]; text = string(yr(k)), offset = off, align = al, fontsize = 7.5, font = :bold, color = :darkred,
          glowcolor = (:white, 0.9), glowwidth = 1.5)
end

# legend
els = Any[PolyElement(color = parse(RGBf, c), strokecolor = :grey40, strokewidth = 0.4) for (_, c) in GROUPS]
labs = Any[n for (n, _) in GROUPS]
push!(els, PolyElement(color = parse(RGBf, KCOL), strokecolor = :grey40, strokewidth = 0.4)); push!(labs, "Prealps klippen")
push!(els, PolyElement(color = RGBf(0.93, 0.93, 0.93), strokecolor = :grey40, strokewidth = 0.4)); push!(labs, "Quaternary, lakes")
append!(els, [LineElement(color = :black, linewidth = 0.6), LineElement(color = :black, linewidth = 1.8),
              LineElement(color = :black, linewidth = 1.0)])
append!(labs, ["Fault", "Major fault", "Canton of Valais"])
push!(els, MarkerElement(marker = :star5, markersize = 9, color = :red, strokecolor = :black, strokewidth = 0.6))
push!(labs, "Historical earthquake\n(Mw ≥ $(HMIN), year)")
Legend(fig[1, 2], els, labs; framevisible = false, labelsize = 7.5, patchsize = (12, 8), rowgap = 1, padding = (0, 0, 0, 0),
       valign = :center, tellheight = false)
W = 400.0
colsize!(fig.layout, 1, Fixed(W)); rowsize!(fig.layout, 1, Fixed(W * diff([R.N...])[1] / diff([R.E...])[1]))
colgap!(fig.layout, 6)
resize_to_layout!(fig)
save(joinpath(FIGDIR, "simple_map.png"), fig; px_per_unit = PPU)
run(`magick $(joinpath(FIGDIR, "simple_map.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "simple_map.jpg"))`)
println("Wrote ", joinpath(FIGDIR, "simple_map.jpg"))
