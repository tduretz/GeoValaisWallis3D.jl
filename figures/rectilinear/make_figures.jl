# Figures of the model on the rectilinear grid, and of the data sets combined in it.
#     julia --project=figures -t auto figures/rectilinear/make_figures.jl [figure ...]
# Figures: overview layers sections subsoil gravity density morcles (default: all). Output: figures/rectilinear/*.jpg (needs ImageMagick).
# density runs the density inversion of the Bouguer anomaly (invert_density: GMG voxel_grav / voxel_grav_adjoint + LSQR);
# GVW_BACKEND=metal runs it on the Apple GPU (Float32), otherwise on the CPU (Float64, slow). Its result is cached in
# data/output/density_inversion_figure.jls (delete it to rerun).
# Uses the cached data of data/raw/ (downloads what is missing, as the examples do).
using GeoValaisWallis3D, CairoMakie, Statistics, Serialization

const FIGDIR = @__DIR__
mkpath(FIGDIR)
const WHICH = isempty(ARGS) ? ["overview", "layers", "sections", "subsoil", "gravity", "density", "morcles"] : ARGS
const R = valais_region()
CairoMakie.activate!(type = "png", px_per_unit = 1.25)
set_theme!(fontsize = 13, Axis = (titlesize = 14, titlefont = :regular, xgridvisible = false, ygridvisible = false),
           Axis3 = (titlefont = :regular,))

# places for orientation (LV95, km)
const PLACES = [("Monthey", 2562.0, 1122.5), ("Martigny", 2571.5, 1105.5), ("Sion", 2594.0, 1120.0),
                ("Sierre", 2607.0, 1127.0), ("Visp", 2634.5, 1127.0), ("Brig", 2642.0, 1129.5),
                ("Zermatt", 2624.5, 1097.0), ("Leukerbad", 2614.5, 1136.5)]
# cross-sections of the "sections" figure
const SEC_A = (name = "A", E = 2594.0)          # N–S through Sion
const SEC_B = (name = "B", N = 1120.0)          # W–E along the Rhône valley at Sion

function hillshade(z, dx; az = 315.0, alt = 45.0, exag = 1.0)
    z = replace(z, NaN => 0.0) .* exag
    gx = similar(z); gy = similar(z)
    nx, ny = size(z)
    for j in 1:ny, i in 1:nx
        gx[i, j] = (z[min(i + 1, nx), j] - z[max(i - 1, 1), j]) / ((min(i + 1, nx) - max(i - 1, 1)) * dx)
        gy[i, j] = (z[i, min(j + 1, ny)] - z[i, max(j - 1, 1)]) / ((min(j + 1, ny) - max(j - 1, 1)) * dx)
    end
    a, e = deg2rad(az), deg2rad(alt)
    lx, ly, lz = cos(e) * sin(a), cos(e) * cos(a), sin(e)
    @. (-gx * lx - gy * ly + lz) / sqrt(gx^2 + gy^2 + 1)
end
shade!(ax, x, y, topo; kw...) = heatmap!(ax, x, y, hillshade(topo, x[2] - x[1]; kw...), colormap = :grays, colorrange = (0.2, 1.05))
function places!(ax; color = :black, names = true)
    for (n, e, nn) in PLACES
        scatter!(ax, [e], [nn], color = color, markersize = 6, strokecolor = :white, strokewidth = 1)
        names && text!(ax, e, nn, text = n, offset = (4, 3), fontsize = 12, color = color, glowcolor = (:white, 0.8), glowwidth = 2)
    end
end
mapaxis(f; kw...) = Axis(f; aspect = DataAspect(), xlabel = "E (km, LV95)", ylabel = "N (km)", kw...)
limits_region!(ax) = limits!(ax, R.E..., R.N...)
# JPEG (quality 85): the shaded relief makes PNGs of 3–8 MB; as JPEG they stay below ~1 MB for the README
function savefig(name, fig; quality = 85)
    png = joinpath(tempdir(), name * ".png"); save(png, fig)
    jpg = joinpath(FIGDIR, name * ".jpg")
    run(`magick $png -quality $quality $jpg`)            # ImageMagick
    println("written figures/rectilinear/$name.jpg ($(round(filesize(jpg) / 1e6, digits = 2)) MB)")
end
nanmask(a, m) = (b = Float64.(a); b[m] .= NaN; b)

# --------------------------------------------------------------------------------------------- overview
if "overview" in WHICH
    dx = 0.1
    x, y, topo = fetch_topography(R; dx)
    t = tectonic_map_on_grid(x, y)
    m = read_morcles()
    fig = Figure(size = (1500, 820))
    ax = mapaxis(fig[1, 1], title = "Topography (swissALTIRegio) and tectonic units (swisstopo 1:500 000, level 2)")
    shade!(ax, x, y, topo)
    used = sort(unique(t.level2[t.level2 .> 0]))
    cols = Makie.to_colormap(:tab20)
    code = zeros(size(t.level2)) .* NaN
    for (k, c) in enumerate(used)
        code[t.level2 .== c] .= k
    end
    heatmap!(ax, x, y, code, colormap = cgrad(cols[1:length(used)], length(used), categorical = true),
             colorrange = (0.5, length(used) + 0.5), alpha = 0.55, nan_color = :transparent)
    contour!(ax, x, y, topo, levels = [0.372], color = (:navy, 0.8), linewidth = 0.8)       # Lake Geneva shore
    mx, my = extrema(m.x), extrema(m.y)
    lines!(ax, [mx[1], mx[2], mx[2], mx[1], mx[1]], [my[1], my[1], my[2], my[2], my[1]], color = :black, linewidth = 2)
    text!(ax, mx[2], my[2], text = "Morcles 3D model", align = (:left, :top), fontsize = 11, offset = (3, -3), glowcolor = (:white, 0.8), glowwidth = 2)
    lines!(ax, [SEC_A.E, SEC_A.E], collect(R.N), color = :black, linestyle = :dash)
    lines!(ax, collect(R.E), [SEC_B.N, SEC_B.N], color = :black, linestyle = :dash)
    text!(ax, SEC_A.E, R.N[2], text = "A'", align = (:left, :top), offset = (4, -4)); text!(ax, SEC_A.E, R.N[1], text = "A", align = (:left, :bottom), offset = (4, 4))
    text!(ax, R.E[1], SEC_B.N, text = "B", align = (:left, :bottom), offset = (4, 4)); text!(ax, R.E[2], SEC_B.N, text = "B'", align = (:right, :bottom), offset = (-4, 4))
    places!(ax)
    limits_region!(ax)
    Legend(fig[1, 2], [PolyElement(color = (cols[k], 0.75)) for k in eachindex(used)], t.names2[used], "tectonic unit",
           framevisible = false, labelsize = 11, rowgap = 0)
    colsize!(fig.layout, 1, Relative(0.78))
    savefig("overview", fig)
end

# ------------------------------------------------------------------------------------- interfaces and layers
if "layers" in WHICH
    dx = 0.25
    x, y, topo = fetch_topography(R; dx)
    _, _, _, tmud = fetch_swissbedrock(R; dx)
    I = model_interfaces(x, y, topo, tmud)
    fig = Figure(size = (1500, 760))
    panels = [
        ("Topography (swissALTIRegio)", topo, :batlowW, (0.3, 4.2), "elevation (km)"),
        ("Quaternary thickness (swissBEDROCK)", nanmask(1e3 .* I.quat_thickness, I.quat_thickness .<= 0.002), Reverse(:lapaz), (0, 600), "thickness (m)"),
        ("Base of consolidated sediments (3D-ALPS)", I.base_cs, :batlow, (-12, 3), "elevation (km)"),
        ("Upper / lower crust boundary (3D-ALPS, Spada Moho)", I.conrad, :batlow, (-35, -10), "elevation (km)"),
        ("European Moho (Spada et al. 2013)", I.moho_eu, :batlow, (-60, -28), "elevation (km)"),
        ("Adriatic Moho (Spada et al. 2013)", I.moho_ad, :batlow, (-60, -10), "elevation (km)"),
    ]
    for (k, (title, A, cm, cr, lab)) in enumerate(panels)
        r, c = (k - 1) ÷ 3 + 1, (k - 1) % 3 + 1
        g = fig[r, c] = GridLayout()
        ax = mapaxis(g[1, 1]; title)
        shade!(ax, x, y, topo)
        hm = heatmap!(ax, x, y, A, colormap = cm, colorrange = cr, alpha = k == 1 ? 0.55 : 0.8, nan_color = :transparent)
        k >= 3 && contour!(ax, x, y, A, levels = range(cr..., step = k >= 5 ? 5 : 2.5), color = (:black, 0.5), linewidth = 0.6)
        places!(ax; names = false)
        limits_region!(ax)
        Colorbar(g[1, 2], hm, label = lab, height = Relative(0.7))
        r == 1 || hidexdecorations!(ax, label = false, ticklabels = false, ticks = false)
    end
    savefig("layers", fig)
end

# ------------------------------------------------------------------------------------------ cross-sections
if "sections" in WHICH
    maps = valais_model_maps(R; dx = 0.25, dz_fine = 0.025)
    ia = argmin(abs.(maps.x .- SEC_A.E)); jb = argmin(abs.(maps.y .- SEC_B.N))
    A = valais_model_block(maps, ia:ia, eachindex(maps.y); temperature = true)
    B = valais_model_block(maps, eachindex(maps.x), jb:jb; temperature = true)
    sq(a) = dropdims(a, dims = findfirst(==(1), size(a)))
    phcols = [:white, "#e9c46a", "#8fb8de", "#c0504d", "#7f6a93", "#3d5a40", "#2a9d8f"]
    phnames = ["air", "Quaternary", "consolidated sediments", "upper crust", "lower crust", "mantle", "Adriatic mantle"]
    # phases 0–9: with glacier ice, lake water and the synthetic Quaternary fill east of Visp (phase 9, not data)
    phcm = cgrad([phcols; "#bfe3f2"; "#2f6db5"; "#d6589f"], 10, categorical = true)
    fig = Figure(size = (1500, 1250))
    secs = [(A, maps.y, "A–A' (N–S, E = $(SEC_A.E) km)", "N (km)"), (B, maps.x, "B–B' (W–E, N = $(SEC_B.N) km)", "E (km)")]
    for (c, (S, h, name, xl)) in enumerate(secs)
        ph = Float64.(sq(S.Phases)); air = ph .== 0
        ax1 = Axis(fig[1, c], title = "$name: phases", ylabel = "elevation (km)")
        heatmap!(ax1, h, maps.z, ph, colormap = phcm, colorrange = (-0.5, 9.5))
        ax2 = Axis(fig[2, c], title = "$name: Vs (first-order velocity laws)", ylabel = "elevation (km)")
        h2 = heatmap!(ax2, h, maps.z, nanmask(sq(S.Vs), air), colormap = :lipari, colorrange = (0.3, 4.6), nan_color = :white)
        ax3 = Axis(fig[3, c], title = "$name: temperature (3D-ALPS-TR)", ylabel = "elevation (km)")
        h3 = heatmap!(ax3, h, maps.z, nanmask(sq(S.Temperature), air), colormap = :lajolla, colorrange = (0, 1200), nan_color = :white)
        contour!(ax3, h, maps.z, nanmask(sq(S.Temperature), air), levels = 200:200:1200, color = (:black, 0.5), linewidth = 0.6, labels = true, labelsize = 9)
        ax4 = Axis(fig[4, c], title = "$name: phases near the surface (vertically stretched)", ylabel = "elevation (km)", xlabel = xl)
        heatmap!(ax4, h, maps.z, ph, colormap = phcm, colorrange = (-0.5, 9.5))
        for ax in (ax1, ax2, ax3)
            ylims!(ax, -70, 5); xlims!(ax, extrema(h)...)
        end
        xlims!(ax4, extrema(h)...); ylims!(ax4, -1.0, 4.6)
        c == 2 && (Colorbar(fig[2, 3], h2, label = "Vs (km/s)"); Colorbar(fig[3, 3], h3, label = "T (°C)"))
    end
    Legend(fig[1, 3], [PolyElement(color = phcols[k], strokecolor = :grey60, strokewidth = 0.5) for k in 2:7], phnames[2:7], framevisible = false)
    Legend(fig[4, 3], [PolyElement(color = phcols[k], strokecolor = :grey60, strokewidth = 0.5) for k in 2:4], phnames[2:4], framevisible = false)
    savefig("sections", fig)
end

# ------------------------------------------------------------------------------ seismic subsoil classes (CREALP)
if "subsoil" in WHICH
    sm = subsoil_map(R; dx = 0.05)
    clcols = ["#3b5b92", "#5aa0c8", "#9ccf7a", "#f2c14e", "#e8743b", "#b5179e"]   # A (rock) … E (soft), F (special)
    clcm = cgrad(clcols, 6, categorical = true)
    cls = nanmask(sm.class, sm.class .== 0)
    ssm = Float64.(sm.ssm .> 0)
    fig = Figure(size = (1500, 1450))
    ax = mapaxis(fig[1, 1:2], title = "Seismic subsoil classes SIA 261 (BAFU national map; Rhône valley 1:25 000 maps of CREALP / canton of Valais), release $(sm.release)")
    shade!(ax, sm.x, sm.y, sm.topo)
    heatmap!(ax, sm.x, sm.y, cls, colormap = clcm, colorrange = (0.5, 6.5), nan_color = :transparent)
    contour!(ax, sm.x, sm.y, ssm, levels = [0.5], color = :black, linewidth = 1.2)
    places!(ax); limits_region!(ax)
    labels = ["A rock", "B", "C", "D", "E", "F special"]
    Legend(fig[1, 3], [[PolyElement(color = c) for c in clcols]; LineElement(color = :black)],
           [["$(SUBSOIL_CLASSES[k])" * (k == 1 ? " (rock)" : k == 5 ? " (thin soft layer on rock)" : k == 6 ? " (special)" : "") for k in 1:6];
            "spectral microzonation (classes replaced)"], "class", framevisible = false)
    # the subsoil map draped on the topography: Rhône valley from Martigny to Sierre
    ex, ny_ = (2566.0, 2612.0), (1100.0, 1132.0)
    ix = findall(e -> ex[1] <= e <= ex[2], sm.x); iy = findall(n -> ny_[1] <= n <= ny_[2], sm.y)
    xs, ys, zs = sm.x[ix], sm.y[iy], sm.topo[ix, iy]
    hs = clamp.(hillshade(zs, 0.05), 0, 1)
    rgb = map(CartesianIndices(zs)) do I
        g = 0.35 + 0.6hs[I]
        c = cls[ix[I[1]], iy[I[2]]]
        isnan(c) ? RGBf(g, g, g) : (k = Makie.to_color(clcols[Int(c)]); RGBf(k.r * (0.55 + 0.5g), k.g * (0.55 + 0.5g), k.b * (0.55 + 0.5g)))
    end
    ax3 = Axis3(fig[2, 1:3], title = "The same map draped on the topography: Rhône valley, Martigny–Sion–Sierre (vertical exaggeration 1.5, view from the south-west)",
                aspect = (ex[2] - ex[1], ny_[2] - ny_[1], 1.5 * 4.0), azimuth = -0.35π, elevation = 0.17π,
                xlabel = "E (km)", ylabel = "N (km)", zlabel = "z (km)", protrusions = 30)
    surface!(ax3, xs, ys, zs, color = rgb, shading = NoShading)
    for (n, e, nn) in PLACES
        (ex[1] <= e <= ex[2] && ny_[1] <= nn <= ny_[2]) || continue
        i = argmin(abs.(xs .- e)); j = argmin(abs.(ys .- nn))
        text!(ax3, Point3f(e, nn, zs[i, j] + 0.6), text = n, fontsize = 14, align = (:center, :bottom), color = :black, glowcolor = (:white, 0.85), glowwidth = 3)
    end
    zlims!(ax3, 0.3, 4.3)
    rowsize!(fig.layout, 1, Relative(0.5))
    savefig("subsoil", fig)
end

# --------------------------------------------------------------------------------------------- gravity
if "gravity" in WHICH
    gm = gravity_maps(R; dx = 0.25)
    fig = Figure(size = (1500, 900))
    panels = [
        ("Complete Bouguer anomaly, atlas 1:100 000 (points)", gm.bouguer, (-200, 20), Reverse(:RdBu), true),
        ("Complete Bouguer anomaly, map 1:500 000 (contours)", gm.bouguer500k, (-200, 20), Reverse(:RdBu), false),
        ("Attraction of the topography (2670 kg/m³)", gm.gtopo, (0, 300), :lajolla, false),
        ("Free-air anomaly = Bouguer + topography", gm.freeair, (-200, 200), Reverse(:RdBu), false),
    ]
    for (k, (title, A, cr, cm, pts)) in enumerate(panels)
        g = fig[(k - 1) ÷ 2 + 1, (k - 1) % 2 + 1] = GridLayout()
        local ax = mapaxis(g[1, 1]; title)
        shade!(ax, gm.x, gm.y, gm.topo)
        # diverging maps centred on zero (Bouguer: range not symmetric, so centre the colormap explicitly)
        crr = cm === :lajolla ? cr : (-1, 1) .* maximum(abs, cr)
        hm = heatmap!(ax, gm.x, gm.y, A, colormap = cm, colorrange = crr, alpha = 0.8, nan_color = :transparent)
        contour!(ax, gm.x, gm.y, A, levels = range(-300, 300, step = 20), color = (:black, 0.35), linewidth = 0.5)
        pts && scatter!(ax, gm.atlas.E, gm.atlas.N, markersize = 1.5, color = (:black, 0.5))
        k == 4 && scatter!(ax, gm.network.E, gm.network.N, marker = :utriangle, markersize = 8, color = :white, strokecolor = :black, strokewidth = 1)
        places!(ax; names = false); limits_region!(ax)
        Colorbar(g[1, 2], hm, label = "mGal", height = Relative(0.7))
    end
    Label(fig[0, 1:2], "swisstopo gravity: atlas points (dots), LSN2004 stations (triangles, free-air check: −3.6 ± 2.6 mGal)", fontsize = 14)
    savefig("gravity", fig)
end

# ------------------------------------------------------------------------- density inversion of the Bouguer anomaly
if "density" in WHICH
    const PAD, DXI, SIGMA = 20.0, 1.0, 2.0          # lateral padding and node spacing [km], data error [mGal]
    cache = datadir("output", "density_inversion_figure.jls")
    res = if isfile(cache)
        deserialize(cache)
    else
        if get(ENV, "GVW_BACKEND", "cpu") == "metal"
            @eval using Metal
            backend, ft = Base.invokelatest(() -> Metal.MetalBackend()), Float32
        else
            backend, ft = nothing, Float64
        end
        # starting model: the density of the 3D model (250 m), averaged onto the nodes of the inversion grid
        maps = valais_model_maps(R; dx = 0.25, dz_fine = 0.05, morcles = true)
        mb = valais_model_block(maps)
        air = mb.Phases .== 0
        padded = ValaisRegion((R.E[1] - PAD, R.E[2] + PAD), (R.N[1] - PAD, R.N[2] + PAD), R.z)
        xg, yg, topo = fetch_topography(padded; dx = DXI); topo = replace(topo, NaN => 0.0)
        zg = let zs = collect(-3.0:0.25:4.5), dz = 0.25     # 250 m down to −3 km, then growing by 25 % per level
            while zs[1] > R.z[1]
                dz = min(1.25dz, 4.0); pushfirst!(zs, max(zs[1] - dz, R.z[1]))
            end
            zs
        end
        g = density_on_grid(maps.x, maps.y, maps.z, mb.Rho, air, xg, yg, zg; topo)
        mb = nothing; GC.gc()
        c0 = bouguer_contrast(g.rho, g.rockfrac, zg)
        active = g.rockfrac .>= 0.5
        at = fetch_gravity_atlas(R; margin = PAD)
        sel = (xg[1] + 2 .<= at.E .<= xg[end] - 2) .& (yg[1] + 2 .<= at.N .<= yg[end] - 2) .& .!isnan.(at.bouguer)
        E, N, H, dobs = at.E[sel], at.N[sel], at.h[sel], at.bouguer[sel]
        inv = invert_density(xg, yg, zg, c0.contrast, active, topo, (E, N, H), dobs, SIGMA; z0 = 1.0, β = 2.0,
                             backend, float_type = ft)
        drho = zeros(size(inv.drho)); drho[active] .= inv.drho[active] ./ g.rockfrac[active]
        r = (; xg, yg, zg, topo, active, rho0 = g.rho, drho, E, N, dobs, dg0 = inv.dg0, dg = inv.dg, offset = inv.offset,
             iterations = inv.iterations, rms_history = inv.rms_history)
        serialize(cache, r); r
    end
    (; xg, yg, zg, topo, active, rho0, drho, E, N, dobs) = res
    inner = (R.E[1] .<= E .<= R.E[2]) .& (R.N[1] .<= N .<= R.N[2])
    rstart = dobs .- res.dg0 .- res.offset; rstart .-= mean(rstart[inner])     # starting model, same regional plane
    rinv = dobs .- res.dg
    rms(a) = sqrt(mean(abs2, a))
    box!(ax) = lines!(ax, [R.E[1], R.E[2], R.E[2], R.E[1], R.E[1]], [R.N[1], R.N[1], R.N[2], R.N[2], R.N[1]], color = :black, linestyle = :dash)
    fig = Figure(size = (1500, 1180))
    g1 = fig[1, 1] = GridLayout(); g2 = fig[2, 1] = GridLayout(); g3 = fig[3, 1] = GridLayout()
    dm = dobs .- mean(dobs[inner])
    for (n, (v, t, cr)) in enumerate([(dm, "observed Bouguer anomaly (atlas, mean removed)", 60),
                                      (rstart, "residual of the starting model: rms $(round(rms(rstart[inner]), digits = 1)) mGal", 40),
                                      (rinv, "residual of the inverted model: rms $(round(rms(rinv[inner]), digits = 1)) mGal", 8)])
        local ax = Axis(g1[1, 2n - 1], aspect = DataAspect(), title = t, titlesize = 13, xlabel = "E (km)", ylabel = n == 1 ? "N (km)" : "")
        sc = scatter!(ax, E, N, color = v, colormap = Reverse(:RdBu), colorrange = (-cr, cr), markersize = 3)
        contour!(ax, xg, yg, topo, levels = [1.0, 2.5], color = (:black, 0.3), linewidth = 0.5); box!(ax)
        Colorbar(g1[1, 2n], sc, label = "mGal", height = Relative(0.6))
    end
    local hm
    for (n, zz) in enumerate([0.0, -5.0, -15.0, -35.0])
        k = argmin(abs.(zg .- zz))
        local ax = Axis(g2[1, n], aspect = DataAspect(), title = "density change, z = $(round(zg[k], digits = 1)) km",
                        xlabel = "E (km)", ylabel = n == 1 ? "N (km)" : "")
        hm = heatmap!(ax, xg, yg, ifelse.(active[:, :, k], drho[:, :, k], NaN), colormap = Reverse(:RdBu), colorrange = (-200, 200), nan_color = :transparent)
        box!(ax); places!(ax; names = false)
    end
    Colorbar(g2[1, 5], hm, label = "Δρ (kg/m³)", height = Relative(0.6))
    i = argmin(abs.(xg .- SEC_A.E))
    ax = Axis(g3[1, 1], xlabel = "N (km)", ylabel = "elevation (km)", title = "A–A' (E = $(xg[i]) km): inverted density")
    h1 = heatmap!(ax, yg, zg, ifelse.(active[i, :, :], rho0[i, :, :] .+ drho[i, :, :], NaN), colormap = :batlow, colorrange = (2300, 3400), nan_color = :transparent)
    Colorbar(g3[1, 2], h1, label = "ρ (kg/m³)")
    ax = Axis(g3[1, 3], xlabel = "N (km)", title = "A–A': density change")
    h2 = heatmap!(ax, yg, zg, ifelse.(active[i, :, :], drho[i, :, :], NaN), colormap = Reverse(:RdBu), colorrange = (-200, 200), nan_color = :transparent)
    Colorbar(g3[1, 4], h2, label = "Δρ (kg/m³)")
    ax = Axis(g3[1, 5], xlabel = "LSQR iteration", ylabel = "rms misfit (mGal)", yscale = log10, yticks = [2, 5, 10, 20, 50, 100], title = "convergence (stops at σ = $(SIGMA) mGal)")
    lines!(ax, 0:length(res.rms_history) - 1, res.rms_history, color = "#2a78d6", linewidth = 2)
    hlines!(ax, [SIGMA], color = :gray, linestyle = :dash)
    colsize!(g3, 5, Relative(0.22))
    rowsize!(fig.layout, 1, Relative(0.3)); rowsize!(fig.layout, 2, Relative(0.27))
    Label(fig[0, 1], "Density inversion of the swisstopo Bouguer anomaly (GMG voxel_grav + voxel_grav_adjoint, LSQR, Li & Oldenburg depth weighting): " *
                     "$(length(E)) atlas points, $(count(active)) unknowns, $(res.iterations) iterations", fontsize = 14)
    savefig("density", fig)
end

# ------------------------------------------------------------------------------------------------ Morcles
if "morcles" in WHICH
    m = read_morcles()
    nx, ny, nz = size(m.unit)
    top = zeros(Int, nx, ny)                         # surface geology: the highest unit of each column
    for j in 1:ny, i in 1:nx
        k = findlast(!=(0), @view m.unit[i, j, :]); k === nothing || (top[i, j] = m.unit[i, j, k])
    end
    n = length(MORCLES_UNITS)
    cm = cgrad([Makie.to_color("#9e6b5a"); [get(cgrad(:roma), (k - 1) / (n - 2)) for k in 1:n-1]], n, categorical = true)
    fig = Figure(size = (1500, 700))
    ax = mapaxis(fig[1, 1], title = "Nappe de Morcles 3D model (Thornton et al. 2018): surface units")
    heatmap!(ax, m.x, m.y, nanmask(top, top .== 0), colormap = cm, colorrange = (0.5, n + 0.5), nan_color = :white)
    jc = argmin(abs.(m.y .- (m.y[1] + m.y[end]) / 2))
    lines!(ax, [m.x[1], m.x[end]], [m.y[jc], m.y[jc]], color = :black, linestyle = :dash)
    places!(ax)
    xlims!(ax, extrema(m.x)...); ylims!(ax, extrema(m.y)...)
    ax2 = Axis(fig[1, 2], title = "W–E section at N = $(round(m.y[jc], digits = 1)) km (dashed line)", xlabel = "E (km)", ylabel = "elevation (km)", aspect = DataAspect())
    heatmap!(ax2, m.x, m.z, nanmask(m.unit[:, jc, :], m.unit[:, jc, :] .== 0), colormap = cm, colorrange = (0.5, n + 0.5), nan_color = :white)
    xlims!(ax2, extrema(m.x)...)
    Legend(fig[1, 3], [PolyElement(color = cm[k]) for k in 1:n], MORCLES_UNITS, "formation (old → young)", framevisible = false, rowgap = 0, labelsize = 11)
    colsize!(fig.layout, 2, Relative(0.55))
    savefig("morcles", fig)
end

# ------------------------------------------------------------------------------- showcase (one 4:5 image, e.g. LinkedIn)
# Not in the default list: julia --project=figures -t auto figures/rectilinear/make_figures.jl showcase (needs a display: GLMakie).
# The 3D panel is rendered alone with GLMakie (depth buffer), trimmed with ImageMagick and placed
# as images; the rest is drawn with CairoMakie in the LaTeX font.
if "showcase" in WHICH
    W = 1600                                          # logical width of the image (px_per_unit 2 -> 3200 px wide)
    tex = (; regular = Makie.texfont(), bold = Makie.texfont(:bold), italic = Makie.texfont(:italic))
    ink, muted = RGBf(0.09, 0.09, 0.09), RGBf(0.33, 0.33, 0.31)
    shadecol(c, g) = (k = Makie.to_color(c); RGBf(k.r * (0.45 + 0.6g), k.g * (0.45 + 0.6g), k.b * (0.45 + 0.6g)))
    grey(g) = RGBf(0.3 + 0.65g, 0.3 + 0.65g, 0.3 + 0.65g)
    tmp = mktempdir()
    # render a 3D scene alone (GLMakie), trim the white border; returns the image file
    function render3d(name, sz, draw!)
        @eval using GLMakie
        Base.invokelatest() do
            GLMakie.activate!(px_per_unit = 2)
            f = Figure(size = sz, fonts = tex, figure_padding = 0)
            ax = Axis3(f[1, 1]; protrusions = 0, viewmode = :fit)
            hidedecorations!(ax); hidespines!(ax)
            draw!(ax)
            png = joinpath(tmp, name * ".png"); save(png, f)
            run(`magick $png -trim +repage $png`)
            CairoMakie.activate!(type = "png", px_per_unit = 2)
            png
        end
    end
    loadimg(f) = rotr90(Makie.FileIO.load(f))
    function imgaxis!(pos, f)
        img = loadimg(f)
        ax = Axis(pos, aspect = DataAspect(), backgroundcolor = :transparent)
        hidedecorations!(ax); hidespines!(ax)
        image!(ax, img, interpolate = true)
        ax, size(img)
    end

    # ---- 3D 1: subsoil classes draped on the Rhône valley
    sm = subsoil_map(R; dx = 0.05)
    clcols = ["#3b5b92", "#5aa0c8", "#9ccf7a", "#f2c14e", "#e8743b", "#b5179e"]
    ex, ny_ = (2566.0, 2612.0), (1100.0, 1132.0)
    ix = findall(e -> ex[1] <= e <= ex[2], sm.x); iy = findall(n -> ny_[1] <= n <= ny_[2], sm.y)
    zs = sm.topo[ix, iy]; hs = clamp.(hillshade(zs, 0.05), 0, 1)
    icecol, lakecol, quakecol = "#f2f9ff", "#0d2a5c", "#ffd23f"
    iceshade(hs) = (c = Makie.to_color(icecol); RGBf(c.r * (0.72 + 0.3hs), c.g * (0.72 + 0.3hs), c.b * (0.72 + 0.3hs)))
    BWh = ice_water_thickness(R, sm.topo; dx = 0.05)         # glaciers (Grab et al. 2021) and lakes (swissBATHY3D)
    rgb = [sm.class[ix[I[1]], iy[I[2]]] == 0 ? (BWh.ice[ix[I[1]], iy[I[2]]] > 0.01 ? iceshade(hs[I]) : grey(hs[I])) :
           shadecol(clcols[sm.class[ix[I[1]], iy[I[2]]]], hs[I]) for I in CartesianIndices(zs)]
    hero = render3d("hero", (W, 760), ax -> begin
        ax.aspect = (ex[2] - ex[1], ny_[2] - ny_[1], 1.5 * 4.0); ax.azimuth = -0.35π; ax.elevation = 0.15π
        surface!(ax, sm.x[ix], sm.y[iy], zs, color = rgb, shading = NoShading)
        for (n, e, nn) in PLACES
            (ex[1] <= e <= ex[2] && ny_[1] <= nn <= ny_[2]) || continue
            i = argmin(abs.(sm.x[ix] .- e)); j = argmin(abs.(sm.y[iy] .- nn))
            text!(ax, Point3f(e, nn, zs[i, j] + 0.7), text = n, fontsize = 30, align = (:center, :bottom), color = ink,
                  glowcolor = (:white, 0.9), glowwidth = 4)
        end
        zlims!(ax, 0.3, 4.3)
    end)

    # ---- maps of the whole region (CairoMakie, LaTeX font)
    dx = 0.1
    x, y, topo = fetch_topography(R; dx)
    hsr = hillshade(topo, dx)
    rshade!(ax) = heatmap!(ax, x, y, hsr, colormap = :grays, colorrange = (-0.1, 1.15))
    BW = ice_water_thickness(R, topo; dx)                                     # glaciers (Grab et al. 2021), lakes (swissBATHY3D)
    SQ = fetch_seismicity()
    inst = findall((SQ.time .>= "1975") .& .!isnan.(SQ.z)); inst = inst[sortperm(SQ.mag[inst])]
    kh = findall((SQ.time .< "1975") .& (SQ.mag .>= 5.5))
    Ee, Ne, Ze = read_moho_spada(1); Ea, Na, Za = read_moho_spada(2)
    xm = x[1:5:end]; ym = y[1:5:end]
    meu = -interpolate_scattered(Ee, Ne, Ze, xm, ym; radius = 7.5)
    mad = -interpolate_scattered(Ea, Na, Za, xm, ym; radius = 7.5, maxdist = 5.0)
    BG = fetch_bouguer_500k(R; margin = 0); kbg = findall(rem.(BG.bouguer, 10) .== 0)      # contours every 10 mGal (of 2)
    F = fetch_focal_mechanisms(); RL = read_relocations_truttmann2023()
    Zb = (E = (2581.0, 2611.0), N = (1115.0, 1137.0))                         # zoom on the St-Léonard and Anzère sequences
    xz, yz, tz = fetch_topography(ValaisRegion(Zb.E, Zb.N, R.z); dx = 0.05)
    seqcol = Dict("St-Léonard" => "#c0504d", "Anzère" => "#2a78d6")

    fig = Figure(size = (W, 3000), fonts = tex, backgroundcolor = :white, figure_padding = (36, 36, 24, 24))
    Label(fig[1, 1:2], "GeoValaisWallis3D.jl", fontsize = 64, font = :bold, color = ink, halign = :left, tellwidth = false)
    Label(fig[2, 1:2], "An open 3D geological and geophysical model of Valais/Wallis, built in Julia with GeophysicalModelGenerator.jl",
          fontsize = 27, color = muted, halign = :left, tellwidth = false)
    cap(pos, s) = Label(pos, s, fontsize = 31, font = :bold, color = ink, halign = :left, tellwidth = false)
    sub(pos, s) = Label(pos, s, fontsize = 21, color = muted, halign = :left, tellwidth = false)
    hbar(pos, hm, lab; kw...) = Colorbar(pos, hm; label = lab, vertical = false, flipaxis = false, width = Relative(0.85), height = 14,
                                         labelsize = 20, ticklabelsize = 18, kw...)
    function regionaxis(pos)
        ax = Axis(pos, aspect = DataAspect(), backgroundcolor = :white)
        hidedecorations!(ax); limits_region!(ax); ax
    end
    function towns!(ax, idx; fs = 19)
        for (n, e, nn) in PLACES[idx]
            scatter!(ax, [e], [nn], color = ink, markersize = 7, strokecolor = :white, strokewidth = 1)
            text!(ax, e, nn, text = n, fontsize = fs, offset = (5, 3), color = ink, glowcolor = (:white, 0.85), glowwidth = 3)
        end
    end

    cap(fig[3, 1:2], "Seismic subsoil classes of the Rhône valley (CREALP / BAFU)")
    _, hsz = imgaxis!(fig[4, 1:2], hero)
    Legend(fig[5, 1:2], [PolyElement(color = c) for c in clcols], ["A rock", "B", "C", "D", "E thin soft layer", "F special"],
           "SIA 261 class:", orientation = :horizontal, titleposition = :left, framevisible = false, labelsize = 24, titlesize = 24,
           titlefont = :regular, colgap = 14, tellwidth = false)

    # glaciers and lakes
    g1 = fig[6, 1] = GridLayout(alignmode = Outside(), valign = :top)
    cap(g1[1, 1], "Glaciers and lakes")
    sub(g1[2, 1], "ice thickness (Grab et al. 2021), lake depth (swissBATHY3D)")
    ax = regionaxis(g1[3, 1]); rshade!(ax)
    hi = heatmap!(ax, x, y, nanmask(1e3 .* BW.ice, BW.ice .< 0.005), colormap = cgrad([:lightskyblue1, :royalblue3, :midnightblue]), colorrange = (0, 500))
    hw = heatmap!(ax, x, y, nanmask(1e3 .* BW.water, BW.water .< 0.002), colormap = :deep, colorrange = (0, 300))
    towns!(ax, [1, 3, 6, 7])
    text!(ax, 2643.0, 1150.0, text = "Aletsch", fontsize = 19, align = (:center, :center), color = ink, glowcolor = (:white, 0.85), glowwidth = 3)
    text!(ax, 2553.0, 1138.0, text = "Lac Léman", fontsize = 19, align = (:left, :center), color = ink, glowcolor = (:white, 0.85), glowwidth = 3)
    gb1 = g1[4, 1] = GridLayout()
    hbar(gb1[1, 1], hi, "ice (m)"); hbar(gb1[1, 2], hw, "water (m)")
    # seismicity
    g2 = fig[6, 2] = GridLayout(alignmode = Outside(), valign = :top)
    cap(g2[1, 1], "Seismicity")
    sub(g2[2, 1], "SED: $(length(inst)) earthquakes since 1975, historical Mw ≥ 5.5 (stars)")
    ax = regionaxis(g2[3, 1]); rshade!(ax)
    sc = scatter!(ax, SQ.E[inst], SQ.N[inst], color = SQ.depth[inst], colormap = Reverse(:viridis), colorrange = (0, 15),
                  markersize = 2.5 .+ 2.0 .* max.(SQ.mag[inst], 0) .^ 1.5, strokecolor = (:black, 0.4), strokewidth = 0.3)
    scatter!(ax, SQ.E[kh], SQ.N[kh], marker = :star5, markersize = 5 .* SQ.mag[kh] .- 6, color = :red, strokecolor = :black, strokewidth = 0.8)
    for yv in unique(first.(SQ.time[kh], 4))
        k = kh[findall(==(yv), first.(SQ.time[kh], 4))]; k = k[argmax(SQ.mag[k])]
        text!(ax, SQ.E[k], SQ.N[k], text = yv, offset = (9, -4), fontsize = 17, color = ink, glowcolor = (:white, 0.85), glowwidth = 3)
    end
    lines!(ax, [Zb.E[1], Zb.E[2], Zb.E[2], Zb.E[1], Zb.E[1]], [Zb.N[1], Zb.N[1], Zb.N[2], Zb.N[2], Zb.N[1]], color = ink, linewidth = 1.5)
    hbar(g2[4, 1], sc, "depth (km)"; width = Relative(0.5))

    # Moho and Bouguer anomaly
    g3 = fig[7, 1] = GridLayout(alignmode = Outside(), valign = :top)
    cap(g3[1, 1], "Moho and gravity")
    sub(g3[2, 1], "Moho depth (Spada et al. 2013), Bouguer anomaly every 10 mGal (swisstopo)")
    ax = regionaxis(g3[3, 1])
    hm = heatmap!(ax, xm, ym, meu, colormap = Reverse(:lajolla), colorrange = (30, 60))
    heatmap!(ax, xm, ym, nanmask(mad, isnan.(mad) .| (mad .> meu)), colormap = Reverse(:lajolla), colorrange = (30, 60))
    contour!(ax, xm, ym, replace(mad, NaN => 100.0), levels = [60.0], color = ink, linewidth = 1.5, linestyle = :dash)
    scatter!(ax, BG.E[kbg], BG.N[kbg], color = (ink, 0.55), markersize = 1.8)
    towns!(ax, [3, 6])
    text!(ax, 2655.0, 1080.0, text = "Adriatic\nMoho", fontsize = 19, align = (:center, :bottom), color = ink, glowcolor = (:white, 0.85), glowwidth = 3)
    hbar(g3[4, 1], hm, "Moho depth (km)"; width = Relative(0.5))
    # sequences north of Sion: relocations and focal mechanisms
    g4 = fig[7, 2] = GridLayout(alignmode = Outside(), valign = :top)
    cap(g4[1, 1], "Earthquake sequences north of Sion")
    sub(g4[2, 1], "$(length(RL.E)) relocations, $(length(F.E)) focal mechanisms (Truttmann et al. 2023)")
    axs = Axis(g4[3, 1], aspect = DataAspect())
    hidedecorations!(axs)
    heatmap!(axs, xz, yz, hillshade(tz, 0.05), colormap = :grays, colorrange = (0.1, 1.1))
    for s in ("St-Léonard", "Anzère")
        k = RL.sequence .== s
        scatter!(axs, RL.E[k], RL.N[k], color = (seqcol[s], 0.75), markersize = 4 .+ 3 .* max.(RL.mag[k], 0), strokecolor = :black, strokewidth = 0.3)
    end
    for (loc, s, n0r, dn) in (("Anzere", "Anzère", 1135.7, -2.3), ("St-Leonard", "St-Léonard", 1116.3, 2.3))
        ks = findall(==(loc), F.locality); ks = ks[sortperm(F.E[ks])]
        per = cld(length(ks), 2); d = (Zb.E[2] - Zb.E[1] - 2.0) / 10
        for (mm, kk) in enumerate(ks)
            row, col = divrem(mm - 1, per)
            e0 = (Zb.E[1] + Zb.E[2]) / 2 + (col - (per - 1) / 2 + 0.5 * (row % 2) - 0.25) * d; n0 = n0r + row * dn
            lines!(axs, [F.E[kk], e0], [F.N[kk], n0], color = (:black, 0.35), linewidth = 0.6)
            bx, by, bp = beachball(F.strike1[kk], F.dip1[kk], F.rake1[kk]; n = 41)
            r = 1.05
            heatmap!(axs, e0 .+ r .* bx, n0 .+ r .* by, bp, colormap = [:white, seqcol[s]], colorrange = (0, 1), nan_color = :transparent)
            lines!(axs, e0 .+ r .* cos.(range(0, 2π, 60)), n0 .+ r .* sin.(range(0, 2π, 60)), color = :black, linewidth = 0.8)
        end
    end
    for (n, e, nn) in PLACES[[3, 4]]
        scatter!(axs, [e], [nn], color = ink, markersize = 10)
        text!(axs, e, nn, text = n, fontsize = 21, offset = (6, 4), color = ink, glowcolor = (:white, 0.85), glowwidth = 3)
    end
    Legend(g4[4, 1], [MarkerElement(marker = :circle, color = seqcol[s], strokecolor = :black, strokewidth = 0.3, markersize = 16) for s in ("Anzère", "St-Léonard")],
           ["Anzère 2019 (blue beachballs)", "St-Léonard 2014–16 (red)"], orientation = :horizontal, labelsize = 20, framevisible = false, tellwidth = false)
    limits!(axs, Zb.E..., Zb.N...)

    Label(fig[8, 1:2], "Data: swisstopo (swissALTIRegio, swissBATHY3D, Gravimetric Atlas 1:500 000), BAFU / CREALP, Grab et al. (2021), Spada et al. (2013), " *
                       "Swiss Seismological Service, Truttmann et al. (2023).    github.com/tduretz/GeoValaisWallis3D.jl",
          fontsize = 18, color = muted, halign = :left, justification = :left, tellwidth = false, word_wrap = true)
    cw = W - 72                                   # content width (figure padding)
    wm = (cw - 30) / 2                            # width of a map
    rowsize!(fig.layout, 4, Fixed(cw * hsz[2] / hsz[1]))
    for g in (g1, g2, g3); rowsize!(g, 3, Fixed(wm * (R.N[2] - R.N[1]) / (R.E[2] - R.E[1]))); end
    rowsize!(g4, 3, Fixed(wm * (Zb.N[2] - Zb.N[1]) / (Zb.E[2] - Zb.E[1])))
    for g in (g1, g2, g3, g4); rowgap!(g, 1, 2); rowgap!(g, 2, 6); end
    for g in (g1, g2, g3, g4); rowgap!(g, 3, 8); end
    colgap!(fig.layout, 30)
    rowgap!(fig.layout, 6)
    for r in (2, 5, 6); rowgap!(fig.layout, r, 22); end
    resize_to_layout!(fig)
    savefig("showcase", fig; quality = 72)       # four shaded-relief panels at 3200 px
end
