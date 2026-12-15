# The sedimentary infill of the Rhône valley in 3D, from Martigny to Brig: the Quaternary fill (swissBEDROCK, and the
# synthetic fill east of Visp, phase 9) as a body under a transparent relief, with sections across the valley.
#     julia --project=figures figures/synthetic_fill/make_3d.jl          (GLMakie: needs a display; ImageMagick)
# Seen from the east-northeast, down the valley: the synthetic fill (Visp–Brig) in front.
# Output: figures/synthetic_fill/rhone_infill_3d.jpg
using GeoValaisWallis3D, GLMakie, Printf

const FIGDIR = @__DIR__
const BOX = ValaisRegion(E = (2566.0, 2648.0), N = (1100.0, 1136.0))
const DX = 0.1
const VEX = 3.0                                                        # vertical exaggeration
const QMIN = 0.005                                                     # fill thinner than 5 m: not drawn
const SLICES = [2575.0, 2588.0, 2600.0, 2612.0, 2624.0, 2633.0, 2638.0, 2642.0]   # sections across the valley (E, km)
const PLACES = [("Martigny", 2571.5, 1105.5), ("Sion", 2594.0, 1120.0), ("Sierre", 2607.0, 1127.0), ("Visp", 2634.5, 1127.0),
                ("Brig", 2642.0, 1130.0)]

x, y, topo = fetch_topography(BOX; dx = DX)
topo = replace(topo, NaN => 0.0)
_, _, _, q = fetch_swissbedrock(BOX; dx = DX); q = replace(q, NaN => 0.0)
s = synthetic_quaternary_fill(x, y)
syn = s .> q
th = q .+ s
@printf("Fill: %.0f km² (synthetic %.1f km²), max %.0f m\n", count(th .> QMIN) * DX^2, count(syn .& (th .> QMIN)) * DX^2, 1e3maximum(th))

function hillshade(z, dx)
    nx, ny = size(z); g = zeros(nx, ny)
    for j in 2:ny-1, i in 2:nx-1
        gx = (z[i+1, j] - z[i-1, j]) / (2dx); gy = (z[i, j+1] - z[i, j-1]) / (2dx)
        g[i, j] = clamp((-gx * 0.5 + gy * 0.5 + 0.707) / sqrt(gx^2 + gy^2 + 1), 0, 1)
    end
    g
end
hs = hillshade(topo, DX)

# ------------------------------------------------------------------------------------------------- 3D view (GLMakie)
GLMakie.activate!(px_per_unit = 3)
f3 = Figure(size = (1800, 900), figure_padding = 0)
ax = Axis3(f3[1, 1]; aspect = (BOX.E[2] - BOX.E[1], BOX.N[2] - BOX.N[1], VEX * 4.9), azimuth = 0.1π, elevation = 0.16π,
           perspectiveness = 0.3, protrusions = 0, viewmode = :fit)
hidedecorations!(ax); hidespines!(ax)
const CMD = cgrad(:YlOrBr); const CMS = cgrad(:RdPu)
col(c) = syn[c] ? get(CMS, clamp(1e3th[c] / 600, 0, 1)) : get(CMD, clamp(1e3th[c] / 600, 0, 1))
fillc = th .> QMIN
# the base of the fill (the bedrock under it), opaque, coloured by thickness (swissBEDROCK and synthetic in two colour maps)
surface!(ax, x, y, [fillc[c] ? topo[c] - th[c] : NaN for c in CartesianIndices(th)];
         color = [fillc[c] ? col(c) : RGBf(1, 1, 1) for c in CartesianIndices(th)], shading = MultiLightShading)
# its top (the valley floor), lightly tinted; the relief elsewhere, transparent
surface!(ax, x, y, [fillc[c] ? topo[c] : NaN for c in CartesianIndices(th)]; color = fill(RGBAf(0.85, 0.75, 0.45, 0.2), size(th)),
         transparency = true, shading = NoShading)
surface!(ax, x, y, [fillc[c] ? NaN : topo[c] for c in CartesianIndices(th)];
         color = [RGBAf(0.35 + 0.5g, 0.35 + 0.5g, 0.38 + 0.5g, 0.14) for g in hs], transparency = true, shading = NoShading)
# sections across the valley: the infill between its base and the valley floor, and the profile of the relief
for e in SLICES
    i = argmin(abs.(x .- e))
    J = findall(fillc[i, :]); isempty(J) && continue
    J = first(J):last(J)
    zt = [fillc[i, j] ? topo[i, j] : NaN for j in J]; zb = [fillc[i, j] ? topo[i, j] - th[i, j] : NaN for j in J]
    surface!(ax, fill(x[i], length(J), 2), [y[J] y[J]], [zb zt]; color = [col(CartesianIndex(i, j)) for j in J, _ in 1:2],
             shading = NoShading)
    lines!(ax, fill(x[i], length(J)), y[J], zb; color = :black, linewidth = 1.2)
    K = max(1, first(J) - 60):min(length(y), last(J) + 60)
    lines!(ax, fill(x[i], length(K)), y[K], topo[i, K]; color = (:black, 0.55), linewidth = 1.2)
end
# the end of swissBEDROCK
xe = 2634.3; je = findall(1124.0 .<= y .<= 1131.0); ie = argmin(abs.(x .- xe))
lines!(ax, fill(xe, length(je)), y[je], topo[ie, je] .+ 0.05; color = :black, linewidth = 2)
text!(ax, Point3f(xe, 1124.0, maximum(topo[ie, je]) + 0.3); text = "end of\nswissBEDROCK", fontsize = 14, align = (:center, :bottom),
      glowcolor = (:white, 0.85), glowwidth = 2)
for (n, e, nn) in PLACES
    i = argmin(abs.(x .- e)); j = argmin(abs.(y .- nn))
    text!(ax, Point3f(e, nn, topo[i, j] + 0.5); text = n, fontsize = 15, align = (:center, :bottom), glowcolor = (:white, 0.9),
          glowwidth = 2.5)
end
zlims!(ax, -0.6, 4.3)
tmp = joinpath(FIGDIR, "rhone_infill_3d_raw.png")
save(tmp, f3)
run(`magick $tmp -trim +repage $tmp`)

# ---------------------------------------------------------------------------------- composite with the colour bars
using CairoMakie
CairoMakie.activate!(type = "png", px_per_unit = 2)
img = rotr90(Makie.FileIO.load(tmp))
w, h = size(img)
fig = Figure(size = (1500, round(Int, 1300 * h / w) + 90), figure_padding = (4, 10, 4, 4), fontsize = 18)
Label(fig[1, 1:3], @sprintf("Sedimentary infill of the Rhône valley from Brig to Martigny, seen from the east: base of the fill and sections across the valley (relief transparent; vertical exaggeration ×%.0f)", VEX),
      halign = :left, tellwidth = false, fontsize = 17)
axi = Axis(fig[2, 1]; aspect = DataAspect()); hidedecorations!(axi); hidespines!(axi)
image!(axi, img; interpolate = true)
Colorbar(fig[2, 2]; colormap = CMD, colorrange = (0, 600), label = "Quaternary fill, swissBEDROCK (m)", height = Relative(0.6), width = 14)
Colorbar(fig[2, 3]; colormap = CMS, colorrange = (0, 600), label = "Synthetic fill, phase 9 (m)", height = Relative(0.6), width = 14)
colgap!(fig.layout, 8); rowgap!(fig.layout, 0)
resize_to_layout!(fig)
png = joinpath(FIGDIR, "rhone_infill_3d.png")
save(png, fig)
run(`magick $png -quality 88 $(joinpath(FIGDIR, "rhone_infill_3d.jpg"))`)
rm(png); rm(tmp)
println("Wrote ", joinpath(FIGDIR, "rhone_infill_3d.jpg"))
