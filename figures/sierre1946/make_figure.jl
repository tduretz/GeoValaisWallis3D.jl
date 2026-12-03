# Figure 1 of the paper on the 1946 Sierre earthquake: the setting of the earthquake and the challenges of the model.
#     julia --project=figures -t auto figures/sierre1946/make_figure.jl
# (a) map of central Valais: macroseismic intensities of 25 January 1946 (ECOS-09), the seismicity of the SED catalogue in
#     transparency, the 1946 epicentre and the scenario hypocentre; the Quaternary fill of the valleys (swissBEDROCK).
# (b) 3D close-up of the Rhône valley between Sion and Sierre: relief and the sediment fill on two cut faces.
# (c) 3D fence diagram of the whole model (curvilinear mesh): the crust, the Moho, the Adriatic wedge and the seismicity.
# Output: figures/sierre1946/figure1.jpg and figure1.png (needs ImageMagick; the 3D panels use GLMakie, i.e. a display).
# The figure is laid out at its printed size: 510 pt wide (18 cm, a page-wide figure of Seismica), fonts of 7–8 pt; the
# PNG has 8 pixels per point (about 580 dpi).
using GeoValaisWallis3D, CairoMakie, Statistics

const FIGDIR = @__DIR__
const R = valais_region()
const PPU = 8                                                          # pixels per point of the PNG
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 8, Axis = (titlefont = :regular, xgridvisible = false, ygridvisible = false, xticklabelsize = 7,
                                 yticklabelsize = 7, xlabelsize = 7.5, ylabelsize = 7.5, xticksize = 3, yticksize = 3, spinewidth = 0.6,
                                 xtickwidth = 0.6, ytickwidth = 0.6))

# --------------------------------------------------------------------------------------------------------- settings
const MAPBOX = (E = (2562.0, 2660.0), N = (1094.0, 1150.0))          # (a)
const BLOCK = (E = (2580.0, 2616.0), N = (1108.0, 1140.0), zbot = -1.5, cutE = 2588.0, cutN = 1124.0, vex = 2.0)  # (b)
const SCENARIO = (lon = 7.47, lat = 46.37, z = -6.0)                  # hypocentre of the simulations (ValaisRawilWaves)
const PLACES = [("Martigny", 2571.5, 1105.5), ("Sion", 2594.0, 1120.0), ("Sierre", 2607.0, 1127.0), ("Visp", 2634.5, 1127.0),
                ("Brig", 2642.0, 1129.5), ("Leukerbad", 2614.5, 1136.5), ("Monthey", 2562.5, 1122.5)]
const PHCOLS = ["#ffffff", "#e9c46a", "#8fb8de", "#c0504d", "#7f6a93", "#3d5a40", "#2a9d8f"]
const PHNAMES = ["air", "Quaternary fill", "consolidated sediments", "upper crust", "lower crust", "mantle", "Adriatic mantle"]
# macroseismic intensity II–VIII (colours of the USGS ShakeMap scale)
const INTCOLS = ["#bfccff", "#a0e6ff", "#80ffff", "#7aff93", "#ffff00", "#ffc800", "#ff9100"]
const INTCM = cgrad(INTCOLS, 7, categorical = true)
const QCOL = "#e9c46a"
const TEX = (; regular = Makie.texfont(), bold = Makie.texfont(:bold), italic = Makie.texfont(:italic))
const ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII"]

# ---------------------------------------------------------------------------------------------------------- helpers
function hillshade(z, dx; az = 315.0, alt = 45.0, exag = 1.0)
    z = replace(z, NaN => 0.0) .* exag
    nx, ny = size(z); gx = similar(z); gy = similar(z)
    for j in 1:ny, i in 1:nx
        gx[i, j] = (z[min(i + 1, nx), j] - z[max(i - 1, 1), j]) / ((min(i + 1, nx) - max(i - 1, 1)) * dx)
        gy[i, j] = (z[i, min(j + 1, ny)] - z[i, max(j - 1, 1)]) / ((min(j + 1, ny) - max(j - 1, 1)) * dx)
    end
    a, e = deg2rad(az), deg2rad(alt)
    lx, ly, lz = cos(e) * sin(a), cos(e) * cos(a), sin(e)
    @. (-gx * lx - gy * ly + lz) / sqrt(gx^2 + gy^2 + 1)
end
shadecol(c, g) = (k = Makie.to_color(c); RGBf(k.r * (0.45 + 0.6g), k.g * (0.45 + 0.6g), k.b * (0.45 + 0.6g)))
grey(g) = RGBf(0.3 + 0.65g, 0.3 + 0.65g, 0.3 + 0.65g)
mix(a, b, w) = (a = Makie.to_color(a); b = Makie.to_color(b); RGBf((1 - w) * a.r + w * b.r, (1 - w) * a.g + w * b.g, (1 - w) * a.b + w * b.b))
col_index(v, a) = argmin(abs.(v .- a))
msize(m) = 0.5 + 0.45 * max(m, 0.0)^1.5
function tmpfile(name)
    d = joinpath(tempdir(), "sierre1946"); mkpath(d); joinpath(d, name)
end
function render3d(name, sz, draw!)
    @eval using GLMakie
    Base.invokelatest() do
        GLMakie.activate!(px_per_unit = 6)
        f = Figure(size = sz, fonts = TEX, figure_padding = 0)
        ax = Axis3(f[1, 1]; protrusions = 0, viewmode = :fit)
        hidedecorations!(ax); hidespines!(ax)
        draw!(ax)
        png = tmpfile(name * ".png"); save(png, f)
        run(`magick $png -trim +repage $png`)
        CairoMakie.activate!(type = "png", px_per_unit = PPU)
        png
    end
end
function imgaxis!(pos, f)
    img = rotr90(Makie.FileIO.load(f))
    ax = Axis(pos, aspect = DataAspect(), backgroundcolor = :transparent)
    hidedecorations!(ax); hidespines!(ax)
    image!(ax, img, interpolate = true)
    ax, size(img)
end
panel!(pos, s) = Label(pos, s, font = :bold, fontsize = 10, halign = :left, valign = :top, tellwidth = false, tellheight = false,
                       padding = (2, 0, 0, 1))

# ------------------------------------------------------------------------------------------------------------- data
const S = fetch_seismicity()
const M = fetch_macroseismic()                                          # ECOS-09, event −30036
const K46 = findfirst(k -> startswith(S.time[k], "1946-01-25T17") && S.mag[k] >= 5.5, eachindex(S.time))
const SC = let (e, n) = lonlat_to_lv95(SCENARIO.lon, SCENARIO.lat); (E = e, N = n, z = SCENARIO.z) end
instr = findall((S.time .>= "1975") .& .!isnan.(S.z))
hist = findall((S.time .< "1975") .& (S.mag .>= 3.5))
@info "1946 main shock in the SED catalogue: $(S.time[K46]) Mw $(S.mag[K46]) at E $(round(S.E[K46], digits = 1)), N $(round(S.N[K46], digits = 1))"

# ------------------------------------------------------------------------------------------------- (a) map of 1946
function draw_map!(ax)
    rm = ValaisRegion(MAPBOX.E, MAPBOX.N, R.z)
    x, y, t = fetch_topography(rm; dx = 0.1)
    _, _, _, q = fetch_swissbedrock(rm; dx = 0.1)
    q = replace(q, NaN => 0.0)
    hs = clamp.(hillshade(t, 0.1), 0, 1)
    rgb = [q[I] > 0.02 ? mix(grey(hs[I]), shadecol(QCOL, hs[I]), clamp(0.35 + q[I] / 0.4, 0, 0.9)) : grey(hs[I]) for I in CartesianIndices(t)]
    image!(ax, (x[1], x[end]), (y[1], y[end]), rgb, interpolate = false)
    # seismicity: instrumental since 1975 and historical (before 1975) in transparency
    ii = filter(k -> MAPBOX.E[1] <= S.E[k] <= MAPBOX.E[2] && MAPBOX.N[1] <= S.N[k] <= MAPBOX.N[2], instr)
    scatter!(ax, S.E[ii], S.N[ii], color = (:black, 0.25), markersize = msize.(S.mag[ii]), strokewidth = 0)
    hh = filter(k -> k != K46, hist)
    scatter!(ax, S.E[hh], S.N[hh], marker = :star5, color = (:red, 0.3), markersize = 1.3 .* S.mag[hh] .- 1.5,
             strokecolor = (:black, 0.35), strokewidth = 0.2)
    # 1946 intensities (largest on top)
    o = sortperm(M.intensity); o = o[.!isnan.(M.intensity[o])]
    sc = scatter!(ax, M.E[o], M.N[o], color = M.intensity[o], colormap = INTCM, colorrange = (1.5, 8.5),
                  markersize = 5, strokecolor = :black, strokewidth = 0.35)
    # places
    for (n, e, nn) in PLACES
        scatter!(ax, [e], [nn], marker = :rect, color = :white, markersize = 3.2, strokecolor = :black, strokewidth = 0.5)
        text!(ax, e, nn, text = n, offset = (2.5, -2), align = (:left, :top), fontsize = 7, glowcolor = (:white, 0.85), glowwidth = 1)
    end
    # the 1946 main shock (ECOS-09) and the scenario hypocentre
    scatter!(ax, [S.E[K46]], [S.N[K46]], marker = :star5, markersize = 13, color = :red, strokecolor = :black, strokewidth = 0.7)
    text!(ax, S.E[K46], S.N[K46], text = "25 Jan 1946, Mw $(S.mag[K46])", offset = (-6, 2), align = (:right, :bottom), fontsize = 7.5, font = :bold,
          glowcolor = (:white, 0.9), glowwidth = 1.2)
    scatter!(ax, [SC.E], [SC.N], marker = :circle, markersize = 6, color = :white, strokecolor = :black, strokewidth = 0.9)
    scatter!(ax, [SC.E], [SC.N], marker = :circle, markersize = 2, color = :black)
    text!(ax, SC.E, SC.N, text = "scenario", offset = (4, -1), align = (:left, :top), fontsize = 6.5, glowcolor = (:white, 0.9), glowwidth = 1)
    # outline of (b)
    b = BLOCK
    lines!(ax, [b.E[1], b.E[2], b.E[2], b.E[1], b.E[1]], [b.N[1], b.N[1], b.N[2], b.N[2], b.N[1]], color = :black, linewidth = 0.8, linestyle = :dash)
    text!(ax, b.E[1], b.N[2], text = "(b)", offset = (2, -2), align = (:left, :top), fontsize = 7, font = :bold)
    limits!(ax, MAPBOX.E..., MAPBOX.N...)
    return sc
end

# ------------------------------------------------------------------------------------- (b) 3D block of the valley
function render_block(name, sz)
    b = BLOCK
    rb = ValaisRegion(b.E, b.N, (b.zbot, 5.0))
    maps = valais_model_maps(rb; dx = 0.1, z = collect(range(b.zbot, 5.0, length = 3)), morcles = true, glaciers = true, lakes = true)
    x, y, I = maps.x, maps.y, maps.interfaces
    topo = I.topo; q = I.quat_thickness
    hs = clamp.(hillshade(topo, 0.1; exag = 1.0), 0, 1)
    phrgba(p) = Makie.to_color(PHCOLS[clamp(p, 0, 6) + 1])
    # cut-away corner: E > cutE and N < cutN
    cut = (x .> b.cutE) .& (y' .< b.cutN)
    zs = copy(topo); zs[cut] .= NaN
    srgb = [q[I_] > 0.02 ? mix(grey(hs[I_]), shadecol(QCOL, hs[I_]), clamp(0.45 + q[I_] / 0.3, 0, 0.95)) : grey(hs[I_])
            for I_ in CartesianIndices(topo)]
    # a cut face: columns (i, j) along it, nk terrain-following points from zbot to the topography
    nk = 220
    function face(cols)
        n = length(cols)
        Zf = zeros(n, nk); C = Matrix{RGBf}(undef, n, nk)
        for (m, (i, j)) in enumerate(cols)
            col = GeoValaisWallis3D.column_units(I, i, j)
            for k in 1:nk
                z = b.zbot + (topo[i, j] - b.zbot) * (k - 1) / (nk - 1)
                Zf[m, k] = z
                C[m, k] = phrgba(GeoValaisWallis3D._model_point(maps, i, j, z, DEFAULT_VELOCITIES, col)[1])
            end
        end
        Zf, C
    end
    ia = col_index(x, b.cutE); jb = col_index(y, b.cutN)
    jA = findall(<=(y[jb]), y); iB = findall(>=(x[ia]), x)
    ZA, CA = face([(ia, j) for j in jA])
    ZB, CB = face([(i, jb) for i in iB])
    # the box sides (west, north, south-west, east-north faces are hidden: draw only the visible ones)
    S1 = filter(k -> b.E[1] <= S.E[k] <= b.E[2] && b.N[1] <= S.N[k] <= b.N[2], instr)
    render3d(name, sz, ax -> begin
        ax.aspect = (b.E[2] - b.E[1], b.N[2] - b.N[1], b.vex * (maximum(topo) - b.zbot)); ax.azimuth = -0.42π; ax.elevation = 0.19π
        surface!(ax, x, y, zs, color = srgb, shading = NoShading)
        surface!(ax, fill(x[ia], size(ZA)), repeat(y[jA], 1, nk), ZA, color = CA, shading = NoShading)
        surface!(ax, repeat(x[iB], 1, nk), fill(y[jb], size(ZB)), ZB, color = CB, shading = NoShading)
        # outer faces of the remaining block: south (N = N1, E ≤ cutE) and east (E = E2, N ≥ cutN)
        jS = 1; iS = findall(<=(x[ia]), x)
        ZS, CS = face([(i, jS) for i in iS]); surface!(ax, repeat(x[iS], 1, nk), fill(y[jS], size(ZS)), ZS, color = CS, shading = NoShading)
        iE = length(x); jE = findall(>=(y[jb]), y)
        ZE, CE = face([(iE, j) for j in jE]); surface!(ax, fill(x[iE], size(ZE)), repeat(y[jE], 1, nk), ZE, color = CE, shading = NoShading)
        # edges of the cut faces
        for (xx, yy, zz) in ((fill(x[ia], length(jA)), y[jA], topo[ia, jA]), (x[iB], fill(y[jb], length(iB)), topo[iB, jb]))
            lines!(ax, xx, yy, zz .+ 0.02, color = :black, linewidth = 1.0)
        end
        # 1946 intensities on the relief, places
        k = findall(i -> b.E[1] <= M.E[i] <= b.E[2] && b.N[1] <= M.N[i] <= b.N[2] && !isnan(M.intensity[i]) &&
                         !(M.E[i] > b.cutE && M.N[i] < b.cutN), eachindex(M.E))
        tz(e, n) = topo[col_index(x, e), col_index(y, n)]
        scatter!(ax, Point3f.(M.E[k], M.N[k], tz.(M.E[k], M.N[k]) .+ 0.15), color = M.intensity[k], colormap = INTCM,
                 colorrange = (1.5, 8.5), markersize = 10, strokecolor = :black, strokewidth = 0.7)
        for (n, e, nn) in PLACES
            (b.E[1] <= e <= b.E[2] && b.N[1] <= nn <= b.N[2] && !(e > b.cutE && nn < b.cutN) && n != "Leukerbad") || continue
            text!(ax, Point3f(e, nn, tz(e, nn) + 0.9), text = n, fontsize = 15, align = (:center, :bottom), glowcolor = (:white, 0.9), glowwidth = 2)
        end
        scatter!(ax, [Point3f(S.E[K46], S.N[K46], tz(S.E[K46], S.N[K46]) + 0.6)], marker = :star5, markersize = 24, color = :red,
                 strokecolor = :black, strokewidth = 1.0)
        zlims!(ax, b.zbot, maximum(topo) + 1.0)
    end)
end

# ------------------------------------------------------------------------- (c) the whole model: its south and east faces
# The south face (N = N1) crosses the Adriatic mantle wedge (Ivrea) in the south-east; the European Moho deepens to the
# south-east on both faces. Surface: relief, Quaternary fill, glaciers and lakes.
function render_model(name, sz; every = 6)
    maps = valais_curvilinear_maps(R; dx = 0.25)
    x, y = maps.x, maps.y
    topo = maps.z[:, :, end]
    hs = clamp.(hillshade(topo, 0.25), 0, 1)
    BW = ice_water_thickness(R, fetch_topography(R; dx = 0.25)[3]; dx = 0.25)
    q = maps.interfaces.quat_thickness
    srgb = [BW.water[I] > 0.002 ? shadecol("#0d2a5c", hs[I]) : BW.ice[I] > 0.01 ? mix(grey(hs[I]), RGBf(1, 1, 1), 0.75) :
            q[I] > 0.02 ? mix(grey(hs[I]), shadecol(QCOL, hs[I]), 0.7) : grey(hs[I]) for I in CartesianIndices(topo)]
    js = 1; ie = length(x)
    FS = valais_model_block(maps, eachindex(x), js:js); FE = valais_model_block(maps, ie:ie, eachindex(y))
    ZS = maps.z[:, js, :]; ZE = maps.z[ie, :, :]
    phc(p) = Makie.to_color(PHCOLS[p + 1])
    nz = size(maps.z, 3)
    render3d(name, sz, ax -> begin
        ax.aspect = (130, 95, 50); ax.azimuth = -0.42π; ax.elevation = 0.15π
        surface!(ax, x, y, topo, color = srgb, shading = NoShading)
        surface!(ax, repeat(x, 1, nz), fill(y[js], length(x), nz), ZS, color = phc.(FS.Phases[:, 1, :]), shading = NoShading)
        surface!(ax, fill(x[ie], length(y), nz), repeat(y, 1, nz), ZE, color = phc.(FE.Phases[1, :, :]), shading = NoShading)
        for k in 1:every:nz                                                  # mesh levels (every `every`-th)
            lines!(ax, x, fill(y[js] - 0.15, length(x)), ZS[:, k], color = (:black, 0.2), linewidth = 0.35)
            lines!(ax, fill(x[ie] + 0.15, length(y)), y, ZE[:, k], color = (:black, 0.2), linewidth = 0.35)
        end
        for (s, c) in ((:moho, "#14361d"),)                                  # the meshed European Moho
            l = maps.levels[s]
            lines!(ax, x, fill(y[js] - 0.2, length(x)), ZS[:, l], color = c, linewidth = 1.3)
            lines!(ax, fill(x[ie] + 0.2, length(y)), y, ZE[:, l], color = c, linewidth = 1.3)
        end
        b = BLOCK                                                            # outline of (b) on the relief
        tz(e, n) = topo[col_index(x, e), col_index(y, n)] + 0.3
        for (e1, n1, e2, n2) in ((b.E[1], b.N[1], b.E[2], b.N[1]), (b.E[2], b.N[1], b.E[2], b.N[2]), (b.E[2], b.N[2], b.E[1], b.N[2]), (b.E[1], b.N[2], b.E[1], b.N[1]))
            e = range(e1, e2, 80); n = range(n1, n2, 80)
            lines!(ax, e, n, tz.(e, n), color = :black, linewidth = 1.0, linestyle = :dash)
        end
        scatter!(ax, [Point3f(S.E[K46], S.N[K46], tz(S.E[K46], S.N[K46]) + 1.5)], marker = :star5,
                 markersize = 20, color = :red, strokecolor = :black, strokewidth = 0.8)
        zlims!(ax, -70, 5)
    end)
end

# ----------------------------------------------------------------------------------------------------------- figure
blockpng = render_block("block", (520, 430))
fencepng = render_model("model", (520, 430))

W = 510                                                                # 18 cm
fig = Figure(size = (W, 600), fonts = TEX, figure_padding = (2, 6, 2, 2))
ga = fig[1, 1:2] = GridLayout()
ax = Axis(ga[1, 1], aspect = DataAspect(), xlabel = "Easting (km, LV95)", ylabel = "Northing (km)")
sc = draw_map!(ax)
Colorbar(ga[1, 2], sc, label = "macroseismic intensity, 25 Jan 1946 (ECOS-09)", ticks = (2:8, ROMAN[2:8]), height = Relative(0.85),
         width = 6, labelsize = 7, ticklabelsize = 7, ticksize = 2.5, spinewidth = 0.5, tickwidth = 0.5)
colgap!(ga, 4)
panel!(ga[1, 1], "(a)")
Legend(ga[2, 1:2], [MarkerElement(marker = :star5, color = :red, strokecolor = :black, strokewidth = 0.6, markersize = 10),
                    MarkerElement(marker = :star5, color = (:red, 0.35), strokecolor = (:black, 0.4), strokewidth = 0.2, markersize = 6),
                    MarkerElement(marker = :circle, color = (:black, 0.3), markersize = 3.5),
                    [MarkerElement(marker = :circle, color = :white, strokecolor = :black, strokewidth = 0.9, markersize = 6),
                     MarkerElement(marker = :circle, color = :black, markersize = 2)],
                    PolyElement(color = QCOL)],
       ["1946 main shock (ECOS-09)", "earthquakes before 1975, Mw ≥ 3.5", "earthquakes since 1975 (SED)",
        "scenario hypocentre (6 km b.s.l.)", "Quaternary fill (swissBEDROCK)"],
       orientation = :horizontal, framevisible = false, labelsize = 7, nbanks = 2, patchsize = (8, 8), colgap = 8, rowgap = 0, padding = (0, 0, 0, 0),
       tellwidth = false)
rowgap!(ga, 3)
gb = fig[2, 1] = GridLayout(); gc = fig[2, 2] = GridLayout()
_, sb = imgaxis!(gb[1, 1], blockpng); panel!(gb[1, 1], "(b)")
_, sf = imgaxis!(gc[1, 1], fencepng); panel!(gc[1, 1], "(c)")
let b = BLOCK
    Label(gb[2, 1], "Sion–Sierre, $(round(Int, b.E[2] - b.E[1])) × $(round(Int, b.N[2] - b.N[1])) km, to $(-b.zbot) km b.s.l., " *
          "vertical exaggeration ×$(round(Int, b.vex))", fontsize = 7, color = :grey25, tellwidth = false)
end
Label(gc[2, 1], "whole model, $(round(Int, R.E[2] - R.E[1])) × $(round(Int, R.N[2] - R.N[1])) km, to 70 km b.s.l.; " *
      "thin lines: mesh levels", fontsize = 7, color = :grey25, tellwidth = false)
rowgap!(gb, 1); rowgap!(gc, 1)
Legend(fig[3, 1:2], [[PolyElement(color = PHCOLS[k]) for k in 2:7]; LineElement(color = "#14361d", linewidth = 1.3)],
       [PHNAMES[2:7]; "European Moho"], orientation = :horizontal, framevisible = false, labelsize = 7, patchsize = (8, 8), colgap = 6,
       padding = (0, 0, 0, 0), tellwidth = false)
rowsize!(fig.layout, 1, Fixed((W - 50) * (MAPBOX.N[2] - MAPBOX.N[1]) / (MAPBOX.E[2] - MAPBOX.E[1]) + 44))
rowsize!(fig.layout, 2, Fixed(10 + (W - 14) / 2 * max(sb[2] / sb[1], sf[2] / sf[1])))
rowgap!(fig.layout, 4); colgap!(fig.layout, 4)
resize_to_layout!(fig)
png = joinpath(FIGDIR, "figure1.png"); save(png, fig)
jpg = joinpath(FIGDIR, "figure1.jpg"); run(`magick $png -quality 90 $jpg`)
println("written $jpg ($(round(filesize(jpg) / 1e6, digits = 2)) MB), $png; $(round(Int, fig.scene.viewport[].widths[1])) × $(round(Int, fig.scene.viewport[].widths[2])) pt")
