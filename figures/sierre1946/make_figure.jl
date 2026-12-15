# Figure 1 of the paper on the 1946 Sierre earthquake: the setting of the earthquake and the challenges of the model.
#     julia --project=figures -t auto figures/sierre1946/make_figure.jl
# (a) map of central Valais: macroseismic intensities of 25 January 1946 (ECOS-09), the seismicity since 1975 (SED) in
#     transparency, the historical earthquakes of intensity VIII (1584, 1755, 1855, 1946), the scenario hypocentre and the
#     Quaternary fill of the valleys (swissBEDROCK).
# (b) 3D close-up of the Rhône valley between Sion and Sierre on the curvilinear mesh of the wave simulations: relief and the
#     sediment fill on two cut faces, with the mesh lines.
# (c) 3D view of the whole model (curvilinear mesh): the crust, the Moho and the Adriatic mantle wedge.
# Output: figures/sierre1946/figure1.jpg and figure1.png (needs ImageMagick; the 3D panels use GLMakie, i.e. a display).
# The figure is laid out at its printed size: 510 pt wide (18 cm, a page-wide figure of Seismica), fonts of 8–9 pt; the
# PNG has 8 pixels per point (about 580 dpi).
using GeoValaisWallis3D, CairoMakie, Statistics

const FIGDIR = @__DIR__
const R = valais_region()
const PPU = 8                                                          # pixels per point of the PNG
CairoMakie.activate!(type = "png", px_per_unit = PPU)
set_theme!(fontsize = 9, Axis = (titlefont = :regular, xgridvisible = false, ygridvisible = false, xticklabelsize = 8,
                                 yticklabelsize = 8, xlabelsize = 8.5, ylabelsize = 8.5, xticksize = 3, yticksize = 3, spinewidth = 0.6,
                                 xtickwidth = 0.6, ytickwidth = 0.6))

# --------------------------------------------------------------------------------------------------------- settings
const MAPBOX = (E = (2562.0, 2660.0), N = (1094.0, 1150.0))          # (a)
# (b): block, bottom, cut-away corner (E > cutE and N < cutN), vertical exaggeration
const BLOCK = (E = (2589.0, 2611.0), N = (1114.0, 1134.0), zbot = -1.0, cutE = 2598.0, cutN = 1124.0, vex = 2.0)
# the curvilinear mesh of the wave simulations (ValaisRawilWaves cv_0p25hz): levels follow the topography, 1 and 3 km below
# it, the Conrad and the Moho; 100 m spacing in the top km, 200 m to 3 km
const WAVEMESH = (depths = (1.0, 3.0), interfaces = (:conrad, :moho), dz = (0.1, 0.2, 0.5, 0.5, 0.5))
const SCENARIO = (lon = 7.47, lat = 46.37, z = -6.0)                  # hypocentre of the simulations (ValaisRawilWaves)
const PLACES = [("Martigny", 2571.5, 1105.5), ("Sion", 2594.0, 1120.0), ("Sierre", 2607.0, 1127.0), ("Visp", 2634.5, 1127.0),
                ("Monthey", 2562.5, 1122.5), ("Leukerbad", 2614.5, 1136.5)]
# the four historical earthquakes of intensity VIII in the Rhône valley (ECOS-09): date prefix in the SED catalogue, label
const HISTQ = [("1584-03-11", "Aigle 1584"), ("1755-12-09", "Brig-Naters 1755"), ("1855-07-25", "Stalden–Visp 1855"),
               ("1946-01-25T17", "Sierre 1946")]
const PHCOLS = ["#ffffff", "#e9c46a", "#8fb8de", "#c0504d", "#7f6a93", "#3d5a40", "#2a9d8f"]
const PHNAMES = ["Air", "Quaternary fill", "Consolidated sediments", "Upper crust", "Lower crust", "Mantle", "Adriatic mantle"]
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
msize(m) = 0.7 + 0.55 * max(m, 0.0)^1.5
starsize(mw) = 8 + 9 * (mw - 5)                                     # stars of the historical earthquakes, by Mw
# phase 9, the synthetic Quaternary fill east of Visp (not data), in its own colour; ice and water (7, 8) are off here
phc(p) = Makie.to_color(p == 9 ? "#d6589f" : PHCOLS[clamp(p, 0, 6) + 1])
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
# panel label in the top-left corner of a cell, on a white square
function panel!(pos, s; box = true)
    box && Box(pos, width = 17, height = 14, halign = :left, valign = :top, color = :white, strokecolor = :black, strokewidth = 0.6,
               tellwidth = false, tellheight = false)
    Label(pos, s, font = :bold, fontsize = 10, halign = :left, valign = :top, tellwidth = false, tellheight = false,
          padding = (3, 0, 0, 1.5))
end
# a scale bar in 3D: from p along the unit vector d, length L (in data units), ticks at both ends, label at the middle
function scalebar3d!(ax, p, d, L, label; tick = (0.0, 0.0, 0.0), offset = (0, 0), align = (:center, :top), fontsize = 17, lw = 2.2)
    p = Point3f(p); d = Vec3f(d); t = Vec3f(tick)
    q = p + Float32(L) * d
    lines!(ax, [p, q], color = :black, linewidth = lw)
    lines!(ax, [p - t, p + t], color = :black, linewidth = lw); lines!(ax, [q - t, q + t], color = :black, linewidth = lw)
    text!(ax, (p + q) / 2, text = label, fontsize = fontsize, offset = offset, align = align, glowcolor = (:white, 0.9), glowwidth = 2)
end

# ------------------------------------------------------------------------------------------------------------- data
const S = fetch_seismicity()
const M = fetch_macroseismic()                                          # ECOS-09, event −30036
const KH = [findfirst(k -> startswith(S.time[k], d) && S.mag[k] >= 5.5, eachindex(S.time)) for (d, _) in HISTQ]
const K46 = KH[end]
const SC = let (e, n) = lonlat_to_lv95(SCENARIO.lon, SCENARIO.lat); (E = e, N = n, z = SCENARIO.z) end
instr = findall((S.time .>= "1975") .& .!isnan.(S.z))
for (k, (_, l)) in zip(KH, HISTQ)
    @info "$l: $(S.time[k]) Mw $(S.mag[k]) at E $(round(S.E[k], digits = 1)), N $(round(S.N[k], digits = 1))"
end

# ------------------------------------------------------------------------------------------------- (a) map of 1946
function draw_map!(ax)
    rm = ValaisRegion(MAPBOX.E, MAPBOX.N, R.z)
    x, y, t = fetch_topography(rm; dx = 0.1)
    _, _, _, q = fetch_swissbedrock(rm; dx = 0.1)
    q = replace(q, NaN => 0.0)
    hs = clamp.(hillshade(t, 0.1), 0, 1)
    rgb = [q[I] > 0.02 ? mix(grey(hs[I]), shadecol(QCOL, hs[I]), clamp(0.35 + q[I] / 0.4, 0, 0.9)) : grey(hs[I]) for I in CartesianIndices(t)]
    image!(ax, (x[1], x[end]), (y[1], y[end]), rgb, interpolate = false)
    # seismicity since 1975 in transparency
    ii = filter(k -> MAPBOX.E[1] <= S.E[k] <= MAPBOX.E[2] && MAPBOX.N[1] <= S.N[k] <= MAPBOX.N[2], instr)
    scatter!(ax, S.E[ii], S.N[ii], color = (:black, 0.25), markersize = msize.(S.mag[ii]), strokewidth = 0)
    # 1946 intensities (largest on top)
    o = sortperm(M.intensity); o = o[.!isnan.(M.intensity[o])]
    sc = scatter!(ax, M.E[o], M.N[o], color = M.intensity[o], colormap = INTCM, colorrange = (1.5, 8.5),
                  markersize = 6.5, strokecolor = :black, strokewidth = 0.4)
    # places
    for (n, e, nn) in PLACES
        scatter!(ax, [e], [nn], marker = :rect, color = :white, markersize = 4, strokecolor = :black, strokewidth = 0.6)
        text!(ax, e, nn, text = n, offset = (3, -2), align = (:left, :top), fontsize = 8, glowcolor = (:white, 0.85), glowwidth = 1.2)
    end
    # the historical earthquakes of intensity VIII; the 1946 main shock larger
    for (k, (_, l)) in zip(KH, HISTQ)
        big = k == K46
        scatter!(ax, [S.E[k]], [S.N[k]], marker = :star5, markersize = starsize(S.mag[k]), color = big ? :red : (:red, 0.45),
                 strokecolor = :black, strokewidth = 0.7)
        off, al = l == "Aigle 1584" ? ((7, 2), (:left, :bottom)) : l == "Brig-Naters 1755" ? ((0, 7), (:center, :bottom)) :
                  l == "Stalden–Visp 1855" ? ((0, -7), (:center, :top)) : ((-9, 5), (:right, :bottom))
        text!(ax, S.E[k], S.N[k], text = "$l, Mw $(S.mag[k])", offset = off, align = al, fontsize = big ? 9 : 8, font = big ? :bold : :regular,
              glowcolor = (:white, 0.9), glowwidth = 1.5)
    end
    scatter!(ax, [SC.E], [SC.N], marker = :circle, markersize = 7.5, color = :white, strokecolor = :black, strokewidth = 1.1)
    scatter!(ax, [SC.E], [SC.N], marker = :circle, markersize = 2.5, color = :black)
    text!(ax, SC.E, SC.N, text = "Scenario", offset = (5, 1), align = (:left, :bottom), fontsize = 8, glowcolor = (:white, 0.9), glowwidth = 1.2)
    # outline of (b)
    b = BLOCK
    lines!(ax, [b.E[1], b.E[2], b.E[2], b.E[1], b.E[1]], [b.N[1], b.N[1], b.N[2], b.N[2], b.N[1]], color = :black, linewidth = 0.9, linestyle = :dash)
    limits!(ax, MAPBOX.E..., MAPBOX.N...)
    return sc
end

# --------------------------------------------------------------------- (b) 3D block of the valley on the wave mesh
function render_block(name, sz; colevery = 5)
    b = BLOCK
    rb = ValaisRegion(b.E, b.N, (-60.0, 5.0))
    maps = valais_curvilinear_maps(rb; dx = 0.1, depths = WAVEMESH.depths, interfaces = WAVEMESH.interfaces, dz = WAVEMESH.dz,
                                   interface_above = true, glaciers = true, lakes = true)
    x, y, Z, I = maps.x, maps.y, maps.z, maps.interfaces
    topo = Z[:, :, end]; q = I.quat_thickness
    nz = size(Z, 3)
    hs = clamp.(hillshade(topo, 0.1), 0, 1)
    ia = col_index(x, b.cutE); jb = col_index(y, b.cutN)
    zs = copy(topo); zs[(x .> x[ia]) .& (y' .< y[jb])] .= NaN
    srgb = [q[c] > 0.02 ? mix(grey(hs[c]), shadecol(QCOL, hs[c]), clamp(0.45 + q[c] / 0.3, 0, 0.95)) : grey(hs[c]) for c in CartesianIndices(topo)]
    # the visible faces: two cut faces (A: E = cutE, N ≤ cutN; B: N = cutN, E ≥ cutE) and two outer faces (south: N = N1,
    # E ≤ cutE; east: E = E2, N ≥ cutN). Mesh nodes of the face, phases at the nodes, heights clipped at the bottom.
    function face(ii, jj)
        F = valais_model_block(maps, ii, jj)
        Zf = dropdims(Z[ii, jj, :], dims = length(ii) == 1 ? 1 : 2)
        P = dropdims(F.Phases, dims = length(ii) == 1 ? 1 : 2)
        Zf, phc.(P)
    end
    faces = [(ia:ia, findall(<=(y[jb]), y)), (findall(>=(x[ia]), x), jb:jb), (findall(<=(x[ia]), x), 1:1), (length(x):length(x), findall(>=(y[jb]), y))]
    render3d(name, sz, ax -> begin
        ax.aspect = (b.E[2] - b.E[1], b.N[2] - b.N[1], b.vex * (maximum(topo) - b.zbot)); ax.azimuth = -0.42π; ax.elevation = 0.19π
        surface!(ax, x, y, zs, color = srgb, shading = NoShading)
        for (ii, jj) in faces
            Zf, C = face(ii, jj)
            n = size(Zf, 1)
            X = length(ii) == 1 ? fill(x[ii[1]], n, nz) : repeat(x[ii], 1, nz)
            Y = length(jj) == 1 ? fill(y[jj[1]], n, nz) : repeat(y[jj], 1, nz)
            surface!(ax, X, Y, max.(Zf, b.zbot), color = C, shading = NoShading)
            # mesh lines slightly in front of the face: every level (above the bottom), every `colevery`-th column
            dx_, dy_ = length(ii) == 1 ? (0.03, 0.0) : (0.0, -0.03)
            for k in 1:nz
                zk = Zf[:, k]; all(<(b.zbot), zk) && continue
                lines!(ax, X[:, k] .+ dx_, Y[:, k] .+ dy_, ifelse.(zk .< b.zbot, NaN, zk), color = (:black, 0.35), linewidth = 0.45)
            end
            for m in 1:colevery:n
                zk = filter(>=(b.zbot), Zf[m, :])
                lines!(ax, fill(X[m, 1] + dx_, length(zk) + 1), fill(Y[m, 1] + dy_, length(zk) + 1), [b.zbot; zk], color = (:black, 0.35), linewidth = 0.45)
            end
            lines!(ax, X[:, end] .+ dx_, Y[:, end] .+ dy_, Zf[:, end] .+ 0.01, color = :black, linewidth = 1.0)
        end
        # 1946 intensities on the relief, places, the 1946 main shock
        tz(e, n) = topo[col_index(x, e), col_index(y, n)]
        k = findall(i -> b.E[1] <= M.E[i] <= b.E[2] && b.N[1] <= M.N[i] <= b.N[2] && !isnan(M.intensity[i]) &&
                         !(M.E[i] > b.cutE && M.N[i] < b.cutN), eachindex(M.E))
        scatter!(ax, Point3f.(M.E[k], M.N[k], tz.(M.E[k], M.N[k]) .+ 0.12), color = M.intensity[k], colormap = INTCM,
                 colorrange = (1.5, 8.5), markersize = 13, strokecolor = :black, strokewidth = 0.8)
        for (n, e, nn) in PLACES
            (b.E[1] <= e <= b.E[2] && b.N[1] <= nn <= b.N[2] && !(e > b.cutE && nn < b.cutN)) || continue
            text!(ax, Point3f(e, nn, tz(e, nn) + 0.8), text = n, fontsize = 19, align = (:center, :bottom), glowcolor = (:white, 0.9), glowwidth = 2.5)
        end
        scatter!(ax, [Point3f(S.E[K46], S.N[K46], tz(S.E[K46], S.N[K46]) + 0.5)], marker = :star5, markersize = 30, color = :red,
                 strokecolor = :black, strokewidth = 1.2)
        # scale bars at the south-west corner: 5 km along E, 1 km vertical
        scalebar3d!(ax, (b.E[1], b.N[1] - 0.6, b.zbot), (1, 0, 0), 5.0, "5 km"; tick = (0, 0.25, 0), offset = (0, -4))
        scalebar3d!(ax, (b.E[1] - 0.4, b.N[1], b.zbot), (0, 0, 1), 1.0, "1 km"; tick = (0.25, 0, 0), offset = (-6, 0), align = (:right, :center))
        zlims!(ax, b.zbot, maximum(topo) + 0.8)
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
    nz = size(maps.z, 3)
    render3d(name, sz, ax -> begin
        ax.aspect = (130, 95, 50); ax.azimuth = -0.42π; ax.elevation = 0.15π
        surface!(ax, x, y, topo, color = srgb, shading = NoShading)
        surface!(ax, repeat(x, 1, nz), fill(y[js], length(x), nz), ZS, color = phc.(FS.Phases[:, 1, :]), shading = NoShading)
        surface!(ax, fill(x[ie], length(y), nz), repeat(y, 1, nz), ZE, color = phc.(FE.Phases[1, :, :]), shading = NoShading)
        for k in 1:every:nz                                                  # mesh levels (every `every`-th)
            lines!(ax, x, fill(y[js] - 0.15, length(x)), ZS[:, k], color = (:black, 0.2), linewidth = 0.4)
            lines!(ax, fill(x[ie] + 0.15, length(y)), y, ZE[:, k], color = (:black, 0.2), linewidth = 0.4)
        end
        l = maps.levels.moho                                                 # the meshed European Moho
        lines!(ax, x, fill(y[js] - 0.2, length(x)), ZS[:, l], color = "#14361d", linewidth = 1.6)
        lines!(ax, fill(x[ie] + 0.2, length(y)), y, ZE[:, l], color = "#14361d", linewidth = 1.6)
        b = BLOCK                                                            # outline of (b) on the relief
        tz(e, n) = topo[col_index(x, e), col_index(y, n)] + 0.3
        for (e1, n1, e2, n2) in ((b.E[1], b.N[1], b.E[2], b.N[1]), (b.E[2], b.N[1], b.E[2], b.N[2]), (b.E[2], b.N[2], b.E[1], b.N[2]), (b.E[1], b.N[2], b.E[1], b.N[1]))
            e = range(e1, e2, 80); n = range(n1, n2, 80)
            lines!(ax, e, n, tz.(e, n), color = :black, linewidth = 1.2, linestyle = :dash)
        end
        scatter!(ax, [Point3f(S.E[K46], S.N[K46], tz(S.E[K46], S.N[K46]) + 1.5)], marker = :star5,
                 markersize = 24, color = :red, strokecolor = :black, strokewidth = 1.0, depth_shift = -0.02f0)
        # scale bars at the south-west corner: 20 km along E, 20 km vertical
        z0 = minimum(maps.z)
        scalebar3d!(ax, (R.E[1], R.N[1] - 2.5, z0), (1, 0, 0), 20.0, "20 km"; tick = (0, 1.2, 0), offset = (0, -4))
        scalebar3d!(ax, (R.E[1] - 2.0, R.N[1], z0), (0, 0, 1), 20.0, "20 km"; tick = (1.2, 0, 0), offset = (-6, 0), align = (:right, :center))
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
Colorbar(ga[1, 2], sc, label = "Macroseismic intensity, 25 Jan 1946 (ECOS-09)", ticks = (2:8, ROMAN[2:8]), height = Relative(0.9),
         width = 7, labelsize = 8.5, ticklabelsize = 8, ticksize = 2.5, spinewidth = 0.5, tickwidth = 0.5)
colgap!(ga, 4)
Legend(ga[2, 1:2], [[MarkerElement(marker = :star5, color = (:red, 0.45), strokecolor = :black, strokewidth = 0.7, markersize = 11)],
                    MarkerElement(marker = :circle, color = (:black, 0.3), markersize = 4),
                    [MarkerElement(marker = :circle, color = :white, strokecolor = :black, strokewidth = 1.1, markersize = 7.5),
                     MarkerElement(marker = :circle, color = :black, markersize = 2.5)],
                    PolyElement(color = QCOL)],
       ["Historical earthquakes of intensity VIII, size by Mw (ECOS-09)", "Earthquakes since 1975 (SED)", "Scenario hypocentre (6 km b.s.l.)",
        "Quaternary fill (swissBEDROCK)"],
       orientation = :horizontal, framevisible = false, labelsize = 8, nbanks = 2, patchsize = (9, 9), colgap = 10, rowgap = 0,
       padding = (0, 0, 0, 0), tellwidth = false)
rowgap!(ga, 3)
gb = fig[2, 1] = GridLayout(); gc = fig[2, 2] = GridLayout()
_, sb = imgaxis!(gb[1, 1], blockpng); panel!(gb[1, 1], "(b)"; box = false)
_, sf = imgaxis!(gc[1, 1], fencepng); panel!(gc[1, 1], "(c)"; box = false)
let b = BLOCK
    Label(gb[2, 1], "Sion–Sierre on the wave-simulation mesh, vertical exaggeration ×$(round(Int, b.vex))",
          fontsize = 7.5, color = :grey25, tellwidth = false)
end
Label(gc[2, 1], "Whole model, $(round(Int, R.E[2] - R.E[1])) × $(round(Int, R.N[2] - R.N[1])) km; lines: mesh levels",
      fontsize = 7.5, color = :grey25, tellwidth = false)
rowgap!(gb, 1); rowgap!(gc, 1)
Legend(fig[3, 1:2], [[PolyElement(color = PHCOLS[k]) for k in 2:7]; LineElement(color = "#14361d", linewidth = 1.6)],
       [PHNAMES[2:7]; "European Moho"], orientation = :horizontal, framevisible = false, labelsize = 8, patchsize = (9, 9), colgap = 6,
       nbanks = 1, padding = (0, 0, 0, 0), tellwidth = false)
rowsize!(fig.layout, 1, Fixed((W - 55) * (MAPBOX.N[2] - MAPBOX.N[1]) / (MAPBOX.E[2] - MAPBOX.E[1]) + 50))
rowsize!(fig.layout, 2, Fixed(12 + (W - 14) / 2 * max(sb[2] / sb[1], sf[2] / sf[1])))
rowgap!(fig.layout, 4); colgap!(fig.layout, 4)
resize_to_layout!(fig)
# labels on white boxes in the map, sized in points from the laid-out axis: (a) in its top-left corner, (b) in the
# bottom-right corner of the outline of panel (b)
let vp = ax.scene.viewport[].widths, kx = (MAPBOX.E[2] - MAPBOX.E[1]) / vp[1], ky = (MAPBOX.N[2] - MAPBOX.N[1]) / vp[2]
    function labelbox!(e0, n0, w, h, s, fs)                           # box from (e0, n0) (bottom-left), w × h points
        poly!(ax, Rect2f(e0, n0, w * kx, h * ky), color = :white, strokecolor = :black, strokewidth = 0.6)
        text!(ax, e0 + w * kx / 2, n0 + h * ky / 2, text = s, font = :bold, fontsize = fs, align = (:center, :center))
    end
    labelbox!(MAPBOX.E[1], MAPBOX.N[2] - 16ky, 22, 16, "(a)", 10)
    labelbox!(BLOCK.E[2] - 17kx, BLOCK.N[1], 17, 12.5, "(b)", 8)
end
png = joinpath(FIGDIR, "figure1.png"); save(png, fig)
jpg = joinpath(FIGDIR, "figure1.jpg"); run(`magick $png -quality 90 $jpg`)
println("written $jpg ($(round(filesize(jpg) / 1e6, digits = 2)) MB), $png; $(round(Int, fig.scene.viewport[].widths[1])) × $(round(Int, fig.scene.viewport[].widths[2])) pt")
