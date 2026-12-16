# Orientation of the faults and fold axes of the Valais, from the swisstopo Tectonic Map of Switzerland 1:500 000.
#     julia --project=figures figures/tectonics/make_figures.jl
# The tectonic lines (layer tecto_lines_en, `fault_traces`) are cut into their straight segments; a segment counts for the
# canton when its midpoint falls in a commune of the Valais. The map gives map traces only (no dip, no slip vector): the
# azimuth of a segment is that of its trace, between 0 and 180°, and every statistic is weighted by the segment length.
# "Thrust fault" mostly marks the folded nappe contacts, whose traces follow the outcrop pattern rather than a strike;
# "Fault" is a fault of unspecified kinematics; "Major fault" includes the Rhône–Simplon and Canavese faults.
# Figure 1, fault_roses.jpg:
#   (a–e) rose diagrams of the trace azimuths per kind of line (10° bins, petal area ∝ length, mirrored by 180°), with the
#         mean axial azimuth (doubled-angle mean; its resultant length R from 0 = isotropic to 1 = parallel);
#   (f)   P and T axes of the focal mechanisms of the St-Léonard and Anzère sequences (Truttmann et al. 2023), lower
#         hemisphere, equal area.
# Figure 2, fault_orientations.jpg, simpler alternatives:
#   (a) the lines coloured by kind; (b) the faults coloured by azimuth (cyclic colours); (c) the dominant azimuth of the
#   faults in 10 km cells (at least 3 km of faults), tick length ∝ R (a full cell for parallel faults); (d) the azimuth of
#   the fault segments of the canton against the easting (grey: length per 4 km × 10° bin) and its running mean over 10 km.
# Output in figures/tectonics/ (and the PNGs, not committed). Laid out at their printed size: 510 pt wide, fonts of 8–9 pt.
using GeoValaisWallis3D, CairoMakie, Statistics, Printf

const FIGDIR = @__DIR__
const R = valais_region()
const PPU = 8
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 9, Axis = (titlefont = :regular, xgridvisible = false, ygridvisible = false, xticklabelsize = 8,
                                 yticklabelsize = 8, xlabelsize = 8.5, ylabelsize = 8.5, xticksize = 3, yticksize = 3, spinewidth = 0.6,
                                 xtickwidth = 0.6, ytickwidth = 0.6))

# --------------------------------------------------------------------------------------------------------- settings
const DX = 0.25                                                        # grid of the hillshade and the canton mask (km)
const BIN = 10.0                                                       # rose bins (degrees)
const CELL = 10.0                                                      # cells of the orientation ticks, (c) of figure 2 (km)
const FOLDS = ("Axial trace of an anticline or antiform", "Axial trace of a syncline or synform")
const FAULTS = ("Fault", "Major fault", "Thrust fault", "Normal fault")  # the Alpine faults (Variscan faults apart)
const KINDCOL = Dict("Thrust fault" => "#4c72b0", "Fault" => "#c44e52", "Major fault" => "#8c1c13", "Normal fault" => "#55a868",
                     "Variscan fault" => "#8c8c8c", FOLDS[1] => "#dd8452", FOLDS[2] => "#dd8452")
const PLACES = [("Monthey", 2562.5, 1122.5), ("Martigny", 2571.5, 1105.5), ("Sion", 2594.0, 1120.0), ("Sierre", 2607.0, 1127.0),
                ("Visp", 2634.5, 1127.0), ("Brig", 2642.0, 1130.0), ("Zermatt", 2624.5, 1096.5)]
const CYC = cgrad(:romaO)                                              # cyclic: azimuth 0 and 180° have the same colour

# ------------------------------------------------------------------------------------------------------------- data
F = fault_traces(R)
x, y, topo = fetch_topography(R; dx = DX)
gde = communes_on_grid(x, y)
VS = Set(fetch_census_population().bfs)                                # the communes of the Valais
canton = [g in VS for g in gde]
incanton(e, n) = (i = round(Int, (e - x[1]) / DX) + 1; j = round(Int, (n - y[1]) / DX) + 1;
                  1 <= i <= length(x) && 1 <= j <= length(y) && canton[i, j])

# the straight segments: kind, azimuth of the trace in [0, 180), length, midpoint
S = (kind = String[], name = String[], az = Float64[], L = Float64[], E = Float64[], N = Float64[], vs = Bool[])
for k in eachindex(F.kind), i in 1:length(F.E[k])-1
    e1, n1, e2, n2 = F.E[k][i], F.N[k][i], F.E[k][i+1], F.N[k][i+1]
    L = hypot(e2 - e1, n2 - n1); L > 0 || continue
    em, nm = (e1 + e2) / 2, (n1 + n2) / 2
    push!(S.kind, F.kind[k]); push!(S.name, F.name[k]); push!(S.az, mod(atand(e2 - e1, n2 - n1), 180.0)); push!(S.L, L)
    push!(S.E, em); push!(S.N, nm); push!(S.vs, incanton(em, nm))
end
FM = fetch_focal_mechanisms(R)

# the mean axial azimuth (doubled angles) and its resultant length
function axialmean(az, w)
    c, s = sum(w .* cosd.(2az)), sum(w .* sind.(2az))
    return mod(atand(s, c) / 2, 180.0), hypot(c, s) / sum(w)
end
sel(kinds; canton = true) = [S.kind[k] in kinds && (!canton || S.vs[k]) for k in eachindex(S.kind)]
for (lab, kinds) in (("Alpine faults", FAULTS), ("Thrust faults", ("Thrust fault",)), ("Faults", ("Fault",)),
                     ("Major faults", ("Major fault",)), ("Normal faults", ("Normal fault",)), ("Fold axial traces", FOLDS))
    m = sel(kinds); any(m) || (println("$lab: none in the canton"); continue)
    a, r = axialmean(S.az[m], S.L[m])
    @printf("%-18s %7.1f km in the canton, mean azimuth N%03.0f°E, R = %.2f\n", lab, sum(S.L[m]), a, r)
end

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
const HS = clamp.(hillshade(topo, DX), 0, 1)
basemap!(ax) = image!(ax, (x[1] - DX / 2, x[end] + DX / 2), (y[1] - DX / 2, y[end] + DX / 2),
                      [RGBf(0.72 + 0.27g, 0.72 + 0.27g, 0.72 + 0.27g) for g in HS]; interpolate = false)
outline!(ax) = contour!(ax, x, y, Float64.(canton); levels = [0.5], color = :black, linewidth = 0.8)
label!(ax) = for (n, e, nn) in PLACES
    scatter!(ax, [e], [nn]; markersize = 3, color = :black)
    text!(ax, e, nn + 0.8; text = n, fontsize = 7.5, align = (:center, :bottom), color = :black, glowcolor = (:white, 0.85),
          glowwidth = 1.5)
end
function mapaxis(pos, title; xlabel = true, ylabel = true)
    Axis(pos; aspect = DataAspect(), title = title, titlesize = 9, titlealign = :left, limits = (R.E..., R.N...),
         xticks = 2560:20:2680, yticks = 1080:20:1160, xlabel = xlabel ? "Easting (km)" : "", ylabel = ylabel ? "Northing (km)" : "",
         xticklabelsvisible = xlabel, yticklabelsvisible = ylabel)
end
# a trace as one polyline per kind (NaN-separated), for fast drawing
function polylines(mask)
    e = Float64[]; n = Float64[]
    for k in findall(mask)
        append!(e, F.E[k]); append!(n, F.N[k]); push!(e, NaN); push!(n, NaN)
    end
    return e, n
end

# rose diagram on a square Axis, north up, azimuth clockwise; petal radius ∝ sqrt(length fraction) (equal area)
function rose!(ax, az, w; color, rmax = nothing)
    edges = 0:BIN:180
    h = [sum(w[(az .>= edges[b]) .& (az .< edges[b+1])]; init = 0.0) for b in 1:length(edges)-1] ./ sum(w)
    r = sqrt.(h); rm = something(rmax, maximum(r))
    for ring in (0.25, 0.5, 0.75, 1.0) .* rm                           # rings at 1/16, 1/4, 9/16 and 1 of the largest
        lines!(ax, ring .* sind.(0:2:360), ring .* cosd.(0:2:360); color = (:grey, 0.5), linewidth = 0.4)
    end
    for a in 0:30:150
        lines!(ax, rm .* [sind(a), sind(a + 180)], rm .* [cosd(a), cosd(a + 180)]; color = (:grey, 0.5), linewidth = 0.4)
    end
    for b in eachindex(h), s in (0.0, 180.0)                           # the petal and its mirror
        θ = range(edges[b] + s, edges[b+1] + s, length = 6)
        poly!(ax, Point2f.(vcat(0.0, r[b] .* sind.(θ)), vcat(0.0, r[b] .* cosd.(θ))); color = color, strokecolor = :white,
              strokewidth = 0.3)
    end
    a, ρ = axialmean(az, w)
    lines!(ax, 1.08rm .* [sind(a), sind(a + 180)], 1.08rm .* [cosd(a), cosd(a + 180)]; color = :black, linewidth = 1.0,
           linestyle = :dash)
    for (t, θ) in (("N", 0), ("E", 90), ("S", 180), ("W", 270))
        text!(ax, 1.2rm * sind(θ), 1.2rm * cosd(θ); text = t, fontsize = 7.5, align = (:center, :center), color = :grey30)
    end
    limits!(ax, -1.3rm, 1.3rm, -1.3rm, 1.3rm)
    return a, ρ, maximum(h)
end
roseaxis(pos, title) = Axis(pos; aspect = 1, title = title, titlesize = 9, titlealign = :left, xticksvisible = false,
                            yticksvisible = false, xticklabelsvisible = false, yticklabelsvisible = false,
                            leftspinevisible = false, rightspinevisible = false, topspinevisible = false, bottomspinevisible = false)
# lower hemisphere, equal area: (azimuth, plunge) -> (x east, y north) in the unit disc
stereo(az, pl) = (ρ = sqrt(2) * sind((90 - pl) / 2); (ρ * sind(az), ρ * cosd(az)))

# -------------------------------------------------------------------------------------------------- figure 1: roses
fig = Figure(size = (510, 380), figure_padding = (2, 4, 2, 2))
panels = [("(a) Alpine faults", FAULTS, "#333333"), ("(b) Thrust faults (nappe contacts)", ("Thrust fault",), KINDCOL["Thrust fault"]),
          ("(c) Faults, unspecified", ("Fault",), KINDCOL["Fault"]), ("(d) Major faults", ("Major fault",), KINDCOL["Major fault"]),
          ("(e) Fold axial traces", FOLDS, KINDCOL[FOLDS[1]])]
for (p, (title, kinds, col)) in enumerate(panels)
    ax = roseaxis(fig[fld1(p, 3), mod1(p, 3)], title)
    m = sel(kinds)
    a, ρ, hm = rose!(ax, S.az[m], S.L[m]; color = col)
    text!(ax, 0, 0; space = :relative, align = (:left, :bottom), fontsize = 7.5, color = :grey20,
          text = @sprintf("%.0f km\nN%03.0f°E, R = %.2f", sum(S.L[m]), a, ρ))
    text!(ax, 1, 0; space = :relative, align = (:right, :bottom), fontsize = 7, color = :grey40,
          text = @sprintf("outer ring\n%.0f %% per %d°", 100hm, BIN))
end
# (f) P and T axes
ax = roseaxis(fig[2, 3], "(f) P and T axes, focal mech.")
lines!(ax, cosd.(0:2:360), sind.(0:2:360); color = :black, linewidth = 0.6)
for a in 0:90:270
    lines!(ax, [0.95, 1.0] .* sind(a), [0.95, 1.0] .* cosd(a); color = :black, linewidth = 0.6)
end
scatter!(ax, 0.0, 0.0; marker = '+', markersize = 6, color = :grey40)
for (azk, plk, mk, col, lab) in ((:p_azimuth, :p_plunge, :circle, :black, "P"), (:t_azimuth, :t_plunge, :circle, :white, "T"))
    xy = stereo.(FM[azk], FM[plk])
    scatter!(ax, first.(xy), last.(xy); marker = mk, markersize = 5, color = col, strokecolor = :black, strokewidth = 0.6, label = lab)
end
text!(ax, 0, 1.12; text = "N", fontsize = 7.5, align = (:center, :center), color = :grey30)
axislegend(ax; position = :rb, framevisible = false, labelsize = 7.5, patchsize = (6, 6), padding = (0, 0, 0, 0), rowgap = 0)
text!(ax, 0, 0; space = :relative, align = (:left, :bottom), fontsize = 7.5, color = :grey20,
      text = "$(length(FM.E)) events, St-Léonard\n& Anzère (Truttmann+ 2023)")
limits!(ax, -1.3, 1.3, -1.3, 1.3)
colgap!(fig.layout, 4); rowgap!(fig.layout, 6)
save(joinpath(FIGDIR, "fault_roses.png"), fig; px_per_unit = PPU)
run(`magick $(joinpath(FIGDIR, "fault_roses.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "fault_roses.jpg"))`)
println("Wrote ", joinpath(FIGDIR, "fault_roses.jpg"))

# ---------------------------------------------------------------------------------- figure 2: simpler alternatives
fig = Figure(size = (510, 410), figure_padding = (2, 6, 2, 2))
# (a) the lines by kind
ax = mapaxis(fig[1, 1], "(a) Tectonic lines by kind"; xlabel = false)
basemap!(ax)
for kind in ("Thrust fault", "Variscan fault", FOLDS..., "Fault", "Normal fault", "Major fault")
    m = F.kind .== kind; any(m) || continue
    lines!(ax, polylines(m)...; color = KINDCOL[kind], linewidth = kind == "Major fault" ? 1.4 : 0.6,
           linestyle = kind in FOLDS ? :dash : :solid)
end
outline!(ax); label!(ax)
leg = [("Thrust fault (nappe contact)", "Thrust fault"), ("Fault", "Fault"), ("Major fault", "Major fault"),
       ("Normal fault", "Normal fault"), ("Fold axial trace", FOLDS[1]), ("Variscan fault", "Variscan fault")]
Legend(fig[0, 1:2], [LineElement(color = KINDCOL[k], linewidth = k == "Major fault" ? 1.4 : 1.0,
                               linestyle = k in FOLDS ? :dash : :solid) for (_, k) in leg], first.(leg);
       orientation = :horizontal, tellwidth = false, labelsize = 7.5, patchsize = (12, 5), colgap = 8, padding = (0, 0, 0, 0),
       framevisible = false)
# (b) the faults coloured by the azimuth of their segments
ax = mapaxis(fig[1, 2], "(b) Faults by azimuth of the trace"; xlabel = false, ylabel = false)
basemap!(ax)
m = [S.kind[k] in FAULTS for k in eachindex(S.kind)]
ls = [Point2f(S.E[k] - S.L[k] / 2 * sind(S.az[k]), S.N[k] - S.L[k] / 2 * cosd(S.az[k])) =>
      Point2f(S.E[k] + S.L[k] / 2 * sind(S.az[k]), S.N[k] + S.L[k] / 2 * cosd(S.az[k])) for k in findall(m)]
linesegments!(ax, ls; color = S.az[m], colormap = CYC, colorrange = (0, 180), linewidth = 0.9)
outline!(ax); label!(ax)
# the colour wheel: a half-disc (azimuths 0–180 and their mirror)
inset = Axis(fig[1, 2]; width = Relative(0.2), height = Relative(0.27), halign = 0.99, valign = 0.02, aspect = 1,
             backgroundcolor = (:white, 0.8))
hidedecorations!(inset); hidespines!(inset)
for a in 0:5:355
    poly!(inset, Point2f.(vcat(0.0, sind.(range(a, a + 5, 4))), vcat(0.0, cosd.(range(a, a + 5, 4)))); color = CYC[mod(a + 2.5, 180) / 180],
          strokewidth = 0)
end
text!(inset, 0, 1.15; text = "N", fontsize = 7, align = (:center, :bottom)); text!(inset, 1.15, 0; text = "E", fontsize = 7, align = (:left, :center))
limits!(inset, -1.3, 1.5, -1.3, 1.6)
# (c) the dominant azimuth of the faults in cells
ax = mapaxis(fig[2, 1], "(c) Dominant fault azimuth, $(Int(CELL)) km cells")
basemap!(ax)
lines!(ax, polylines([k in FAULTS for k in F.kind])...; color = (:grey30, 0.35), linewidth = 0.4)
ce = R.E[1]+CELL/2:CELL:R.E[2]; cn = R.N[1]+CELL/2:CELL:R.N[2]
tk = Pair{Point2f,Point2f}[]; tc = Float64[]
for e in ce, n in cn
    c = m .& (abs.(S.E .- e) .< CELL / 2) .& (abs.(S.N .- n) .< CELL / 2)
    sum(S.L[c]; init = 0.0) > 3.0 || continue                         # at least 3 km of faults in the cell
    a, ρ = axialmean(S.az[c], S.L[c]); h = 0.48CELL * ρ
    push!(tk, Point2f(e - h * sind(a), n - h * cosd(a)) => Point2f(e + h * sind(a), n + h * cosd(a))); push!(tc, a)
end
linesegments!(ax, tk; color = tc, colormap = CYC, colorrange = (0, 180), linewidth = 2.2)
outline!(ax)
# (d) azimuth against easting, the faults of the canton
ax = Axis(fig[2, 2]; title = "(d) Fault azimuth along the Valais", titlesize = 9, titlealign = :left, xlabel = "Easting (km)",
          ylabel = "Azimuth of the trace (°)", yaxisposition = :right, limits = (R.E..., 0, 180), xticks = 2560:20:2680,
          yticks = (0:45:180, ["N", "NE", "E", "SE", "N"]))
mv = m .& S.vs
eb = R.E[1]:4.0:R.E[2]; ab = 0:10.0:180
H = [sum(S.L[mv .& (eb[i] .<= S.E .< eb[i+1]) .& (ab[j] .<= S.az .< ab[j+1])]; init = 0.0) for i in 1:length(eb)-1, j in 1:length(ab)-1]
heatmap!(ax, eb, ab, replace(H, 0.0 => NaN); colormap = cgrad(:grays, rev = true)[0.15:0.01:1.0] |> cgrad, colorscale = sqrt)
for (lab, kinds, col) in (("thrusts", ("Thrust fault",), KINDCOL["Thrust fault"]), ("faults", ("Fault", "Major fault"), KINDCOL["Fault"]))
    mk = sel(kinds); μ = Float64[]; ec = Float64[]                    # the running mean axial azimuth, 10 km windows
    for e in R.E[1]+5:2.0:R.E[2]-5
        w = mk .& (abs.(S.E .- e) .< 5); sum(S.L[w]; init = 0.0) > 20 || continue   # at least 20 km of lines
        push!(ec, e); push!(μ, axialmean(S.az[w], S.L[w])[1])
    end
    lines!(ax, ec, μ; color = col, linewidth = 1.3, label = "mean, $lab")
end
axislegend(ax; position = :lt, framevisible = false, labelsize = 7, patchsize = (10, 5), padding = (2, 2, 0, 0), rowgap = -2)
colgap!(fig.layout, 6); rowgap!(fig.layout, 6)
save(joinpath(FIGDIR, "fault_orientations.png"), fig; px_per_unit = PPU)
run(`magick $(joinpath(FIGDIR, "fault_orientations.png")) -resize 50% -quality 90 $(joinpath(FIGDIR, "fault_orientations.jpg"))`)
println("Wrote ", joinpath(FIGDIR, "fault_orientations.jpg"))
