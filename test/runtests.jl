using GeoValaisWallis3D
using Test, Statistics

@testset "GeoValaisWallis3D.jl" begin
    @testset "region" begin
        r = valais_region()
        @test r.E[1] < r.E[2] && r.N[1] < r.N[2] && r.z[1] < r.z[2]
    end

    @testset "LV95 <-> lon/lat" begin
        # Matterhorn summit: 7.65861 E, 45.97639 N  ~  LV95 2617.05 / 1091.65 km
        E, N = lonlat_to_lv95(7.65861, 45.97639)
        @test isapprox(E, 2617.05; atol = 0.1)
        @test isapprox(N, 1091.65; atol = 0.1)
        lon, lat = lv95_to_lonlat(E, N)
        @test isapprox(lon, 7.65861; atol = 1e-6) && isapprox(lat, 45.97639; atol = 1e-6)
    end

    @testset "scattered interpolation" begin
        xp = [0.0, 10.0, 0.0, 10.0]; yp = [0.0, 0.0, 10.0, 10.0]; vp = [-30.0, -30.0, -30.0, -30.0]
        out = interpolate_scattered(xp, yp, vp, 0.0:5.0:10.0, 0.0:5.0:10.0; radius = 8.0)
        @test all(out .≈ -30.0)
        out = interpolate_scattered(xp, yp, vp, [50.0], [50.0]; maxdist = 5.0)
        @test isnan(out[1])
    end

    @testset "LGM: trimlines of Kelly et al. (2004)" begin
        t = read_trimlines_kelly2004()
        @test length(t.id) == 175 && t.id == 1:175
        @test all(2.0 .<= t.z .<= 3.2)
        @test all(2550 .<= t.E .<= 2670) && all(1069 .<= t.N .<= 1152)
        @test count(==("PO"), t.flag) == 8
        # Pointe d'Otemma (S), LV03 596800 / 86925, 2880 m
        k = findfirst(==("Pointe d'Otemma (S)"), t.location)
        @test t.E[k] ≈ 2596.8 && t.N[k] ≈ 1086.925 && t.z[k] ≈ 2.88
        # a constant trimline field gives a constant surface where it is defined, NaN far away
        c = (; t..., z = fill(2.5, length(t.z)))
        s = lgm_surface_kelly([2600.0, 2400.0], [1090.0]; trimlines = c)
        @test s[1] ≈ 2.5 && isnan(s[2])
        s = lgm_surface_kelly([2596.8], [1086.925])
        @test 2.7 < s[1] < 2.9
    end

    @testset "plane vectors" begin
        p, d = plane_vectors(90.0, 30.0)                     # dipping 30° to the east
        @test all(isapprox.(d, (cosd(30), 0.0, -sind(30)); atol = 1e-12))
        @test all(isapprox.(p, (sind(30), 0.0, cosd(30)); atol = 1e-12))
        for (a, b) in ((0.0, 0.0), (217.0, 64.0), (359.0, 90.0))
            p, d = plane_vectors(a, b)
            @test isapprox(sum(p .* d), 0.0; atol = 1e-12) && sum(abs2, p) ≈ 1 && sum(abs2, d) ≈ 1 && p[3] >= 0
        end
    end

    @testset "flexural isostasy" begin
        dx = 2.0; n = 128; G = 6.674e-11
        # a uniform load is compensated locally whatever the plate: the Airy root
        for Te in (0.0, 30.0)
            @test all(isapprox.(flexural_root(fill(1.5, n, n), dx; Te = Te), 2670 / 400 * 1.5; rtol = 1e-10))
        end
        # at sea the load is the rock-equivalent depth
        @test all(isapprox.(flexural_root(fill(-2.0, n, n), dx; Te = 0.0), -2.0 * (2670 - 1030) / 400; rtol = 1e-10))
        # a sinusoidal load (even about the edges, so that the mirrored grid is periodic) is damped by 1/(1 + D k⁴/Δρg)
        xs = ((1:n) .- 0.5) .* dx; k = 4π / (n * dx)                       # 2 wavelengths over the grid
        z = repeat(cos.(k .* xs), 1, n)
        Te = 20.0; D = 1e11 * (Te * 1e3)^3 / (12 * (1 - 0.25^2)); phi = 1 / (1 + D * (k / 1e3)^4 / (400 * 9.81))
        @test maximum(abs, flexural_root(2 .+ z, dx; Te = Te) .- (2670 / 400) .* (2 .+ phi .* z)) < 1e-8   # on land
        # Parker: a uniform root is the Bouguer slab; a small sinusoid decays as exp(−k z0)
        @test all(isapprox.(parker_gz(fill(5.0, n, n), dx; drho = 400.0, z0 = 32.0), -2π * G * 400 * 5e3 * 1e5; rtol = 1e-10))
        a = 0.01; amp = 2π * G * 400 * a * 1e3 * 1e5
        g = parker_gz(a .* z, dx; drho = 400.0, z0 = 32.0)
        @test maximum(abs, g .+ amp * exp(-k * 32) .* z) < 1e-3 * amp
    end

    @testset "refined vertical levels" begin
        z = refined_levels(-70.0, 5.0; fine = (-0.6, 1.6), dz_fine = 0.025, dz_max_up = 0.25, dz_max_down = 2.0)
        @test issorted(z) && z[1] ≈ -70.0 && z[end] ≈ 5.0
        dz = diff(z)
        inband = (z[1:end-1] .>= -0.6 - 1e-9) .& (z[2:end] .<= 1.6 + 1e-9)
        @test all(isapprox.(dz[inband], 0.025; atol = 1e-6))
        @test maximum(dz) <= 2.0 + 1e-9
        @test all(dz[z[1:end-1] .>= 1.6] .<= 0.25 + 1e-9)
        # band from bedrock: deepest bedrock and highest significant valley fill
        topo = [0.5 1.0; 2.0 3.0]; tmud = [0.9 0.0; 0.05 0.0]
        lo, hi = fine_band_from_bedrock(topo, tmud; margin = 0.0, q = 1.0)
        @test lo ≈ -0.4 && hi ≈ 2.0
    end

    @testset "gravity: normal gravity and attraction of masses" begin
        # GRS80 normal gravity: 978032.68 mGal at the equator, free-air gradient ≈ 0.3086 mGal/m
        @test isapprox(normal_gravity(0.0, 0.0), 978032.677; atol = 1e-3)
        @test isapprox(normal_gravity(46.0, 0.0) - normal_gravity(46.0, 0.1), 30.85; atol = 0.05)
        G = GeoValaisWallis3D
        # a distant prism acts like a vertical line mass
        p = G._prism_gz(4750.0, 5250.0, -250.0, 250.0, -1000.0, 0.0, 2670.0)
        l = G._column_gz(500.0^2, 2670.0, 5000.0^2, 0.0, -1000.0, 0.0)
        @test isapprox(p, l; rtol = 0.01)
        # 1 km thick slab, 50 × 50 km, station on top: close to the Bouguer plate 2πGρt = 111.96 mGal
        s = 0.0
        for i in -100:99, j in -100:99
            x, y = (i + 0.5) * 250, (j + 0.5) * 250
            s += (abs(x) < 400 && abs(y) < 400) ? G._prism_gz(x - 125, x + 125, y - 125, y + 125, -1000.0, 0.0, 2670.0) :
                 G._column_gz(250.0^2, 2670.0, x^2 + y^2, 0.0, -1000.0, 0.0)
        end
        @test 108 < s < 111.96
    end

    @testset "gravity of a density model (GMG voxel_grav)" begin
        # buried sphere on a stretched z grid: anomaly shape vs analytic (the slice-mean reference
        # only adds a near-constant shift)
        x = collect(0:0.5:40.0); y = collect(0:0.5:40.0)
        z = refined_levels(-20.0, 1.0; fine = (-1.0, 0.5), dz_fine = 0.1, dz_max_up = 0.25, dz_max_down = 1.0)
        rho = [zk > 0 ? 1.0 : 2800.0 + (hypot(xi - 20, yi - 20, zk + 6) <= 2.5 ? 300.0 : 0.0) for xi in x, yi in y, zk in z]
        g = model_gravity(x, y, z, rho; dx = 1.0, dz = 0.25)
        d = (6 + g.z_obs) * 1e3; M = 300 * 4 / 3 * π * 2.5e3^3
        ana(r) = 6.674e-11 * M * d / (r^2 + d^2)^1.5 * 1e5
        j = argmin(abs.(g.y .- 20))
        dmod = g.dg[argmin(abs.(g.x .- 20)), j] - g.dg[argmin(abs.(g.x .- 30)), j]
        @test isapprox(dmod, ana(0.0) - ana(10e3); rtol = 0.12)   # coarse voxels, 8-node averaging in voxel_grav
        # upward continuation of a constant stays constant
        @test all(upward_continue(0:1.0:10, 0:1.0:10, fill(5.0, 11, 11), 2.0) .≈ 5.0)
    end

    @testset "density inversion (GMG voxel_grav_adjoint + LSQR)" begin
        # averaging onto a coarser grid keeps a constant density and the rock fraction
        x = collect(0.125:0.25:9.875); y = copy(x); z = collect(-4.875:0.25:1.875)
        air = [zk > 1.0 for _ in x, _ in y, zk in z]
        g = density_on_grid(x, y, z, fill(2700.0, size(air)), air, 1.0:1.0:9.0, 1.0:1.0:9.0, -4.0:1.0:2.0)
        @test all(g.rho[:, :, 1:5] .≈ 2700) && all(g.rockfrac[:, :, 1:5] .≈ 1) && all(g.rockfrac[:, :, 7] .== 0)
        @test all(g.rockfrac[:, :, 6] .≈ 0.5)                                # node at 1 km: half air
        # trilinear interpolation is exact for a linear field
        xg, yg, zg = 0:2.0:10, 0:2.0:10, -6:1.0:0
        F = [xi + 2yi - 3zk for xi in xg, yi in yg, zk in zg]
        @test interpolate_nodes(xg, yg, zg, F, [1.3], [4.1], [-2.6])[1] ≈ 1.3 + 8.2 + 7.8
        # synthetic inversion: dense block at depth, data with 0.1 mGal noise, regional offset of 20 mGal
        xg = collect(-20.0:2:20); yg = copy(xg); zg = collect(-12.0:1:0)
        X, Y, Z = xyz_grid(xg, yg, zg)
        ρt = 300.0 .* ((abs.(X) .< 5) .& (abs.(Y) .< 5) .& (-9 .< Z .< -3))
        E = vec(X[:, :, 1]); N = vec(Y[:, :, 1]); H = fill(0.0, length(E))
        St = CartData(reshape(E, :, 1, 1), reshape(N, :, 1, 1), reshape(H, :, 1, 1), (h = reshape(H, :, 1, 1),))
        Grid = CartData(X, Y, Z, (z = Z,))
        dobs = vec(voxel_grav(Grid, ρt; stations = St, refMod = zeros(length(zg)), rhoTol = 0)[1]) .+ 20 .+ 0.1 .* randn(length(E))
        inv = invert_density(xg, yg, zg, zeros(size(X)), trues(size(X)), zeros(length(xg), length(yg)), (E, N, H), dobs, 0.1; itmax = 100)
        @test inv.misfit.final < 0.12                                         # at the noise level
        @test inv.misfit.start > 10 * inv.misfit.final
        @test isapprox(mean(inv.offset), 20; atol = 3)                       # the regional offset is recovered
        k = argmax(vec(maximum(inv.drho[11, 11:11, :], dims = 1)))            # depth of the maximum below the centre
        @test -10 <= zg[k] <= -2
    end

    @testset "velocity laws" begin
        l = LayerVelocity(Vp0 = 1.6, dVp = 1.6, Vs0 = 0.35, dVs = 0.9, Vpmax = 2.6, Vsmax = 1.1)
        @test all(GeoValaisWallis3D.velocity(l, 0.0) .≈ (1.6, 0.35))
        @test all(GeoValaisWallis3D.velocity(l, 10.0) .≈ (2.6, 1.1))
        for v in DEFAULT_VELOCITIES
            vp, vs = GeoValaisWallis3D.velocity(v, 1.0)
            @test vp / vs > sqrt(2)     # Lamé λ > 0
        end
    end

    @testset "Morcles voxel lookup" begin
        u = zeros(Int8, 3, 3, 2); u[2, 3, 1] = 5
        m = MorclesModel([2570.0, 2570.05, 2570.1], [1112.0, 1112.05, 1112.1], [0.025, 0.075], u)
        @test morcles_unit_at(m, 2570.05, 1112.1, 0.03) == 5
        @test morcles_unit_at(m, 2600.0, 1112.1, 0.03) == 0
    end

    @testset "model blocks" begin
        # synthetic maps: a block of columns must equal that part of the whole model
        x = collect(2590.0:0.5:2594.5); y = collect(1115.0:0.5:1118.5); z = [-60.0:5.0:-5.0; -4.0:1.0:-1.0; -0.5:0.1:3.0]
        topo = [1.0 + 0.3 * sin(i) + 0.2 * cos(j) for i in eachindex(x), j in eachindex(y)]
        f(v) = fill(v, length(x), length(y))
        I = (; topo, bed = topo .- 0.4, quat_thickness = f(0.4), base_cs = f(-3.0), conrad = f(-20.0), moho_eu = f(-40.0),
             moho_ad = [isodd(i) ? NaN : -30.0 for i in eachindex(x), j in eachindex(y)],
             rho_cs = f(2600.0), rho_uc = f(2700.0), rho_lc = f(2900.0), rho_lm = f(3300.0))
        maps = (; x, y, z, interfaces = I, morcles = nothing)
        whole = valais_model_block(maps; air_value = 0)
        @test size(whole.Vp) == (length(x), length(y), length(z))
        @test all(p -> p in whole.Phases, (PHASES.air, PHASES.quaternary, PHASES.consolidated_sediments, PHASES.upper_crust,
                                           PHASES.lower_crust, PHASES.mantle, PHASES.adriatic_mantle))
        @test all(iszero, whole.Vs[whole.Phases .== PHASES.air])
        for (ix, iy) in ((1:4, 1:8), (3:10, 2:5), (10:10, 8:8))
            part = valais_model_block(maps, ix, iy; air_value = 0)
            @test all(k -> part[k] == whole[k][ix, iy, :], keys(whole))
        end
    end

    @testset "synthetic Quaternary fill" begin
        # a straight valley 1 km wide (21 cells of 50 m): the distance to its edge and the valley-shaped thickness
        dx = 0.05
        valley = falses(60, 41); valley[:, 11:31] .= true
        d = GeoValaisWallis3D._distance_outside(valley, dx)
        @test d[30, 21] ≈ 0.55 && d[30, 11] ≈ 0.05 && d[30, 5] == 0          # centre, first cell inside, outside
        target = copy(valley); target[1:30, :] .= false                      # the fill is only synthetic in half of it
        H = GeoValaisWallis3D._synthetic_thickness(valley, target, dx; Hmax = 0.43, L = 0.26)
        @test H[45, 21] ≈ 0.43 * (1 - exp(-0.55 / 0.26)) && all(iszero, H[1:30, :]) && all(iszero, H[:, 1:10])
        @test H[45, 21] > H[45, 13] > 0                                       # thickest in the middle of the valley
        # block mean onto a coarser grid keeps the mean
        xf = collect(0.025:0.05:2.975); yf = collect(0.025:0.05:2.025)
        A = [Float64(i + j) for i in eachindex(xf), j in eachindex(yf)]
        B = GeoValaisWallis3D._block_mean(xf, yf, A, [0.25, 0.75], [0.25, 0.75])
        @test B[1, 1] ≈ sum(A[1:10, 1:10]) / 100 && B[2, 1] ≈ sum(A[11:20, 1:10]) / 100
        # in the model: the synthetic fill is phase 9, with the velocity law of the Quaternary by default
        x = collect(0.0:1.0:2.0); y = [0.0]; f(v) = fill(v, 3, 1)
        I = (; topo = f(1.0), bed = f(0.6), quat_thickness = f(0.4), quat_synthetic = reshape([false, true, false], 3, 1),
             base_cs = f(-3.0), conrad = f(-20.0), moho_eu = f(-40.0), moho_ad = f(NaN), rho_cs = f(2600.0), rho_uc = f(2700.0),
             rho_lc = f(2900.0), rho_lm = f(3300.0))
        m = valais_model_block((; x, y, z = [-1.0, 0.8, 2.0], interfaces = I, morcles = nothing); air_value = 0)
        @test m.Phases[:, 1, 2] == Int8[PHASES.quaternary, PHASES.synthetic_quaternary, PHASES.quaternary]
        @test m.Vs[1, 1, 2] == m.Vs[2, 1, 2] && m.Phases[2, 1, 1] == PHASES.consolidated_sediments
        @test PHASES.synthetic_quaternary == 9 && check_phase_order(m.Phases).nbad == 0
        # model_interfaces adds the synthetic fill to the data and flags it where it dominates
        @test GeoValaisWallis3D._PHASE_RANK[PHASES.synthetic_quaternary + 1] == GeoValaisWallis3D._PHASE_RANK[PHASES.quaternary + 1]
    end

    @testset "glaciers and lakes" begin
        # cover of a raster on a coarser grid: mean over the covered pixels and covered fraction
        f = tempname() * ".tif"
        GeoValaisWallis3D.AG.create(f; driver = GeoValaisWallis3D.AG.getdriver("GTiff"), width = 10, height = 5,
                                    nbands = 1, dtype = Float32) do ds
            GeoValaisWallis3D._setgeotransform!(ds, [2_600_000.0, 10.0, 0.0, 1_200_050.0, 0.0, -10.0])
            b = GeoValaisWallis3D.AG.getband(ds, 1)
            GeoValaisWallis3D.AG.setnodatavalue!(b, -9999.0)
            # cell 1 (5 × 5 pixels): 20 pixels at 1000 m, 5 without data; cell 2: 4 pixels at 2000 m
            A = fill(-9999f0, 10, 5); A[1:5, 2:5] .= 1000f0; A[6:7, 1:2] .= 2000f0
            GeoValaisWallis3D.AG.write!(b, A)
        end
        x, y, m, c = GeoValaisWallis3D._cover_grid(ValaisRegion(E = (2600.0, 2600.15), N = (1200.0, 1200.05), z = (-1.0, 1.0)), 0.05, [f])
        @test x ≈ [2600.025, 2600.075, 2600.125] && y ≈ [1200.025]
        @test m[1] ≈ 1.0 && c[1] ≈ 20 / 25 && m[2] ≈ 2.0 && c[2] ≈ 4 / 25
        @test isnan(m[3]) && c[3] == 0

        # interfaces and material: ice and water between the topography and the solid surface
        xx = [0.5, 1.5, 2.5]; yy = [0.5]; topo = fill(2.0, 3, 1)
        ice = reshape([0.3, 0.0, 0.0], 3, 1); water = reshape([0.0, 0.2, 0.0], 3, 1); tmud = fill(0.1, 3, 1)
        I0 = model_interfaces(xx, yy, topo, tmud)
        I = model_interfaces(xx, yy, topo, tmud; ice, water)
        @test I.solid ≈ topo .- ice .- water && I.bed ≈ I.solid .- 0.1 && I.bed[3] == I0.bed[3]
        @test I0.solid == I0.topo && all(iszero, I0.ice)
        maps = (; x = xx, y = yy, z = nothing, interfaces = I, morcles = nothing)
        P(i, z) = GeoValaisWallis3D._model_point(maps, i, 1, z)
        @test P(1, 1.9)[1] == PHASES.ice && P(1, 1.9)[3] ≈ 1.9 && P(1, 1.9)[4] == 917
        @test P(2, 1.9)[1] == PHASES.water && P(2, 1.9)[3] == 0 && P(2, 1.9)[4] == 1000
        @test P(1, 1.65)[1] == PHASES.quaternary && P(2, 1.75)[1] == PHASES.quaternary
        # the Quaternary below the ice has the velocity at its depth below the glacier bed, as at the surface elsewhere
        @test P(1, 1.65)[2:3] == P(3, 1.95)[2:3]
        @test P(3, 2.1)[1] == PHASES.air
    end

    @testset "seismicity and focal mechanisms" begin
        # ECOS-09 macroseismic intensities: rows of 8 cells, Roman numerals, ranges, "felt", HTML entities
        html = """<table><tr><td>Macroseismic intensity</td></tr>
            <tr><td>3960</td><td>Sierre</td><td>CH</td><td align="left">46.294</td><td align="left">7.533</td><td>607.0</td><td>127.0</td><td>VIII</td></tr>
            <tr bgcolor="#EDEDED"><td>1950</td><td>Pra Comb&egrave;re VS</td><td>CH</td><td>46.324</td><td>7.436</td><td>599.8</td><td>130.3</td><td>IV-V</td></tr>
            <tr><td>7550</td><td>Scuol</td><td>CH</td><td>46.796</td><td>10.3</td><td>817.0</td><td>186.0</td><td>felt</td></tr></table>"""
        Mi = GeoValaisWallis3D._parse_ecos09_intensities(html)
        @test Mi.place == ["Sierre", "Pra Combère VS", "Scuol"] && Mi.itext == ["VIII", "IV-V", "felt"]
        @test Mi.intensity[1:2] == [8.0, 4.5] && isnan(Mi.intensity[3])
        @test isapprox(Mi.E[1], 2607.3; atol = 0.1) && isapprox(Mi.N[1], 1127.0; atol = 0.1)
        # SED FDSN text: type and magnitude filters, region in LV95
        txt = ["#EventID|Time|Latitude|Longitude|Depth/km|Author|Catalog|Contributor|ContributorID|MagType|Magnitude|MagAuthor|EventLocationName|EventType",
               "a|2020-02-25T14:39:03|46.30722|7.36685|3.26|x||SED|a|MLh|0.91|x|Sion VS|earthquake",
               "b|2020-02-26T16:58:38|46.20048|6.99814|-0.39|x||SED|b|MLh|1.02|x|Monthey VS|quarry blast",
               "c|1946-01-25T17:32:00|46.35|7.4||x||SED|c|Mw|5.8|x|Sierre|earthquake",
               "d|2020-01-01T00:00:00|47.5|8.5|5.0|x||SED|d|MLh|2.0|x|Zurich|earthquake"]
        S = GeoValaisWallis3D._parse_sed_text(txt, valais_region(), 0)
        @test S.id == ["a", "c"] && S.z[1] ≈ -3.26 && isnan(S.z[2]) && S.mag[2] == 5.8 && S.name[1] == "Sion VS"
        @test all(isapprox.(lv95_to_lonlat(S.E[1], S.N[1]), (7.36685, 46.30722); atol = 1e-6))
        @test length(GeoValaisWallis3D._parse_sed_text(txt, valais_region(), 0; eventtype = nothing).id) == 3
        @test GeoValaisWallis3D._parse_sed_text(txt, valais_region(), 0; minmagnitude = 2).id == ["c"]
        # hypocentres above the topography at their epicentre are put at the surface (depth kept, flagged)
        C = GeoValaisWallis3D._clamp_to_surface((; S.E, S.N, z = [2.0, NaN], depth = [-2.0, NaN]), [S.E[1] - 1, S.E[1] + 1],
                                                [S.N[1] - 1, S.N[1] + 1], fill(1.5, 2, 2))
        @test C.z[1] == 1.5 && C.above_surface == [true, false] && C.depth[1] == -2.0 && isnan(C.z[2])
        # focal mechanisms in the SED format (Truttmann et al. 2023, Anzère, 5 Nov 2019 00:54)
        f = tempname()
        write(f, "Yr;Mo;Dy;Hr:Mi;Lat;Lon;Z;Mag;A;Strike1;Dip1;Rake1;Strike2;Dip2;Rake2;Pazim;Pdip;Tazim;Tdip;Q;Type;Loc;Lit;;;\n" *
                 "2019;11;5;00:54;46.318;7.366;5;3.3;1;53;77;159;148;70;14;102;5;10;24;1;SS;ANZ;Anzere;[X];;;\n")
        F = read_focal_mechanisms(f)
        @test F.time == ["2019-11-05T00:54"] && F.z == [-5.0] && F.style == ["SS"] && F.locality == ["Anzere"] && F.reference == ["[X]"]
        # P and T axes from either nodal plane, as in the file (to 1°)
        for (s, d, r) in ((53, 77, 159), (148, 70, 14))
            p, t = pt_axes(s, d, r)
            @test abs(p[1] - 102) <= 1.5 && abs(p[2] - 5) <= 1.5 && abs(t[1] - 10) <= 1.5 && abs(t[2] - 24) <= 1.5
        end
        # beachball: vertical left-lateral fault striking north, compression in the NE and SW quadrants (T axis NE)
        x, y, pol = beachball(0, 90, 0; n = 41)
        at(e, nn) = pol[argmin(abs.(x .- e)), argmin(abs.(y .- nn))]
        @test at(0.5, 0.5) == 1 && at(-0.5, -0.5) == 1 && at(0.5, -0.5) == 0 && at(-0.5, 0.5) == 0 && isnan(pol[1, 1])
        # a normal fault: dilatation at the centre (vertical P axis)
        @test beachball(0, 45, -90; n = 41)[3][21, 21] == 0
    end

    @testset "population" begin
        # census table (PX): cantons, districts and communes; "-" for a missing count
        px = "VALUES(\"Kanton (-) / Bezirk (>>) / Gemeinde (......)\")=\"Schweiz\",\"- Kanton Bern\",\"......0351 Bern\",\n" *
             "\"- Canton du Valais\",\">> District de Sierre\",\"......6248 Sierre\",\"......6235 Chippis\";\n" *
             "VALUES(\"Jahr\")=\"1941\",\"1950\";\nDATA=\n10 20\n1 2\n1 2\n3 4\n3 4\n7144 8112\n1037 \"-\";\n"
        Cp = GeoValaisWallis3D._parse_census_px(px, "Valais")
        @test Cp.bfs == [6248, 6235] && Cp.name == ["Sierre", "Chippis"] && Cp.year == [1941, 1950]
        @test Cp.pop[1, :] == [7144.0, 8112.0] && Cp.pop[2, 1] == 1037.0 && isnan(Cp.pop[2, 2]) && Cp.date[1] ≈ 1941.92
        @test GeoValaisWallis3D._parse_census_px(px, "Bern").bfs == [351]
        @test GeoValaisWallis3D.GWR_PERIODS[8012] == (1919, 1945)
    end

    @testset "thin deposits" begin
        z = [0.0, 0.025, 0.05, 0.075, 0.125, 0.175]          # 25 m cells, then 50 m
        h = GeoValaisWallis3D.top_cell_height
        @test h(z, 0.05) ≈ 0.025 && h(z, 0.07) ≈ 0.025 && h(z, 0.075) ≈ 0.0375 && h(z, 0.13) ≈ 0.05
        @test h(z, -1.0) ≈ 0.025 && h(z, 1.0) ≈ 0.05
        # top cell 25 m (topo 0.05; NaN counts as 0) or 50 m (topo 0.13); half a cell = 12.5 or 25 m
        topo = [0.05 0.05 0.13 0.13 0.05 NaN]
        tmud = [0.010 0.0125 0.020 0.030 NaN 0.010]
        thin = drop_thin_deposits(topo, tmud, z, 0.5)
        @test isequal(thin, [0.0 0.0125 0.0 0.030 NaN 0.0])
        @test isequal(drop_thin_deposits(topo, tmud, z, 0.0), tmud)
        # the top cell is no longer Quaternary where the deposit was dropped
        f(v) = fill(v, 1, 4)
        t = [0.05 0.05 0.13 0.13]
        mk(q) = (; x = [0.0], y = collect(1.0:4.0), z,
                 interfaces = (; topo = t, bed = t .- q, quat_thickness = q, base_cs = f(-1.0), conrad = f(-2.0),
                               moho_eu = f(-3.0), moho_ad = f(NaN), rho_cs = f(2600.0), rho_uc = f(2700.0),
                               rho_lc = f(2900.0), rho_lm = f(3300.0)), morcles = nothing)
        q = tmud[:, 1:4]
        top(P) = [P[1, j, searchsortedlast(z, t[j])] for j in 1:4]
        @test top(valais_model_block(mk(q)).Phases) == fill(PHASES.quaternary, 4)
        @test top(valais_model_block(mk(drop_thin_deposits(t, q, z, 0.5))).Phases) ==
              [PHASES.consolidated_sediments, PHASES.quaternary, PHASES.consolidated_sediments, PHASES.quaternary]
    end

    @testset "curvilinear mesh" begin
        # synthetic interfaces on 6 × 5 columns: sediments that pinch out in one column, a dipping Conrad and Moho
        x, y = collect(0.0:1.0:5.0), collect(0.0:1.0:4.0)
        topo = [1.0 + 0.2sin(a) * cos(b) for a in x, b in y]
        base_cs = topo .- 2.0; base_cs[3, 3] = topo[3, 3]                    # crystalline outcrop: no sediments
        I = (; topo, base_cs, conrad = [-15.0 - a for a in x, _ in y], moho_eu = [-35.0 - 2b for _ in x, b in y])
        S = meshing_surfaces(I, -60.0; fine_depth = 0.5, fine_min = 0.1)
        @test keys(S) == CURVILINEAR_SURFACES
        L = curvilinear_levels(x, y, S; dz = (0.05, 0.25, 1.0, 1.0, 2.0), min_thickness = 0.001)
        z = L.z
        @test size(z) == (6, 5, sum(L.nz) + 1) && all(>(0), diff(z, dims = 3))
        @test L.levels.topography == size(z, 3) && L.levels.bottom == 1
        # topography, Conrad, Moho and bottom are grid levels exactly; base_cs too, except where it pinches out
        for s in (:topography, :conrad, :moho, :bottom)
            @test z[:, :, L.levels[s]] ≈ S[s]
        end
        dev = z[:, :, L.levels.base_cs] .- S.base_cs
        @test count(abs.(dev) .> 1e-9) == 1 && dev[3, 3] < 0
        # the material rules on the mesh: no air, phases change at the meshed levels
        f(v) = fill(v, 6, 5)
        maps = (; x, y, z, morcles = nothing,
                interfaces = (; I..., bed = topo, quat_thickness = f(0.0), moho_ad = f(NaN), rho_cs = f(2600.0),
                              rho_uc = f(2700.0), rho_lc = f(2900.0), rho_lm = f(3300.0)))
        P = valais_model_block(maps).Phases
        @test !(PHASES.air in P)
        k = L.levels.moho
        @test all(P[:, :, k] .== PHASES.mantle) && all(P[:, :, k + 1] .== PHASES.lower_crust)
        # heights made per block of columns = that part of the whole mesh; model blocks without global heights
        mapsS = merge(maps, (; z = nothing, surfaces = S, nz = L.nz, spacing = :uniform, min_thickness = 0.001))
        @test curvilinear_heights(mapsS, 2:4, 3:5) == z[2:4, 3:5, :]
        @test valais_model_block(mapsS, 2:4, 3:5).Phases == P[2:4, 3:5, :]
        # a node exactly on the Moho: the mantle below it by default, the lower crust above it with interface_above
        @test all(valais_model_block(merge(maps, (; interface_above = true))).Phases[:, :, k] .== PHASES.lower_crust)
        # under the Adriatic wedge, a node on the European Moho: mantle below it, Adriatic mantle above it (issue #16)
        mapsW = merge(maps, (; interfaces = merge(maps.interfaces, (; moho_ad = I.moho_eu .+ 5.0))))
        @test all(valais_model_block(mapsW).Phases[:, :, k] .== PHASES.mantle)
        @test all(valais_model_block(merge(mapsW, (; interface_above = true))).Phases[:, :, k] .== PHASES.adriatic_mantle)
        # the units of a column: no zero-thickness units, consecutive units differ, from air down to the mantle
        IW = mapsW.interfaces
        col = column_units(IW, 3, 3)                                     # crystalline outcrop: no sediments
        @test [u.phase for u in col] == Int8[PHASES.air, PHASES.upper_crust, PHASES.lower_crust, PHASES.adriatic_mantle, PHASES.mantle]
        @test col[1].top == Inf && col[end].bottom == -Inf && all(col[n].bottom == col[n + 1].top for n in 1:length(col) - 1)
        @test col[end].top == IW.moho_eu[3, 3]
        # contacts at the European Moho: Adriatic mantle over mantle under the wedge, lower crust over mantle without it
        C = interface_contacts(IW, :moho_eu)
        @test all(C.below .== PHASES.mantle) && all(C.above .== PHASES.adriatic_mantle)
        @test all(interface_contacts(maps.interfaces, :moho_eu).above .== PHASES.lower_crust)
        @test all(interface_contacts(maps.interfaces, :moho_ad).below .== -1)
        # the order of the phases in the columns: the models pass; one node of lower crust between two mantles does not
        for m in (maps, mapsW, merge(mapsW, (; interface_above = true)))
            @test check_phase_order(valais_model_block(m).Phases).nbad == 0
        end
        # the Adriatic wedge is an emplaced body: crust may lie below it (the tapered wedge), in the order of the crust above
        Pb = copy(valais_model_block(mapsW).Phases)
        Pb[2, 2, k] = PHASES.lower_crust                                 # mantle, lower crust, Adriatic mantle: allowed
        @test check_phase_order(Pb).nbad == 0
        col(v...) = reshape(Int8[v...], 1, 1, length(v))
        P1 = col(PHASES.mantle, PHASES.upper_crust, PHASES.adriatic_mantle, PHASES.lower_crust)   # upper crust under lower crust
        R = check_phase_order(P1)
        @test R.nbad == 1 && R.columns == 1 && R.examples[1] == (i = 1, j = 1, k = 3, below = PHASES.adriatic_mantle, above = PHASES.lower_crust)
        @test check_phase_order(col(PHASES.mantle, PHASES.consolidated_sediments, PHASES.adriatic_mantle)).nbad == 1   # wedge over sediments
        @test check_phase_order(col(PHASES.mantle, PHASES.lower_crust, PHASES.adriatic_mantle, PHASES.upper_crust, PHASES.air)).nbad == 0
        # the base of the wedge: the European Moho far from the edge of the Adriatic Moho data, rising to it at the edge
        Ea = [e for e in 10.0:5.0:60.0 for _ in 0.0:5.0:20.0]; Na = [n for _ in 10.0:5.0:60.0 for n in 0.0:5.0:20.0]
        xw = collect(0.0:1.0:40.0); yw = [10.0]
        mad = [x >= 5.0 ? -20.0 : NaN for x in xw, _ in yw]; meu = fill(-50.0, length(xw), 1)
        wb = wedge_base(xw, yw, meu, mad, (Ea, Na); taper = 10.0)
        @test all(isnan, wb[xw .< 5, 1]) && all(wb[xw .>= 17, 1] .== -50.0)
        @test wb[xw .== 6.0, 1][1] > -30.0 && issorted(wb[(xw .>= 5) .& (xw .<= 17), 1], rev = true)
        @test wedge_base(xw, yw, meu, mad, (Ea, Na); taper = 0.0)[xw .>= 5, 1] == meu[xw .>= 5, 1]
        # folded Morcles nappes: upper crust and sediments may alternate inside the Morcles model only
        Pm = fill(Int8(PHASES.upper_crust), 1, 1, 3); Pm[1, 1, 2] = PHASES.consolidated_sediments
        @test check_phase_order(Pm).nbad == 1
        @test check_phase_order(Pm; MorclesUnit = fill(Int8(2), 1, 1, 3)).nbad == 0
        # surfaces parallel to the topography, without base_cs (wave meshes)
        S2 = meshing_surfaces(I, -60.0; depths = (1.0, 3.0), interfaces = (:conrad, :moho))
        @test keys(S2) == (:topography, :fine_base, :below_2, :conrad, :moho, :bottom)
        @test S2.below_2 ≈ topo .- 3.0
        @test_throws ArgumentError meshing_surfaces(I, -60.0; depths = (1.0, 20.0), interfaces = (:conrad, :moho))
        L2 = curvilinear_levels(sbp_nodes(0.0, 5.0, 13), sbp_nodes(0.0, 4.0, 13), meshing_surfaces(
                 (; topo = fill(1.0, 13, 13), base_cs = fill(-1.0, 13, 13), conrad = fill(-15.0, 13, 13), moho_eu = fill(-35.0, 13, 13)),
                 -60.0; depths = (1.0,), interfaces = (:conrad, :moho)); dz = (0.1, 1.0, 2.0, 5.0), spacing = :sbp)
        @test all(>=(12), L2.nz) && L2.z[1, 1, L2.levels.moho] ≈ -35.0
        # a block of columns away from the edges of the domain (the columns of an interior MPI rank): its heights are those of
        # the whole mesh, bit for bit, and its top level is the topography (a node above it would be air)
        xs, ys = sbp_nodes(2565.0, 2625.0, 61), sbp_nodes(1100.0, 1150.0, 49)
        ts = [1.5 + 0.9sin(0.37x) * cos(0.23y) for x in xs, y in ys]
        Is = (; topo = ts, base_cs = ts .- 4.0, conrad = fill(-15.3, 61, 49), moho_eu = [-35.0 + 0.8sin(0.11x + 0.07y) for x in xs, y in ys])
        Ss = meshing_surfaces(Is, -60.0; depths = (1.0,), interfaces = (:conrad, :moho))
        Ls = curvilinear_levels(xs, ys, Ss; dz = (0.1, 1.0, 2.0, 5.0), spacing = :sbp)
        @test Ls.z[:, :, end] == ts
        for (ix, iy) in ((20:40, 15:35), (1:30, 15:35), (20:61, 1:49))
            Lb = curvilinear_levels(xs[ix], ys[iy], map(h -> h[ix, iy], Ss); nz = Ls.nz, spacing = :sbp)
            @test Lb.z == Ls.z[ix, iy, :]
            @test Lb.z[:, :, end] == ts[ix, iy]
        end

        # Bouguer contrast: topography masses against 2670 kg/m³; no contrast in the uniform mantle below the deepest Moho
        c = curvilinear_bouguer_contrast(z, valais_model_block(maps).Rho)
        @test all(abs.(c.contrast[z .< -44.5]) .< 1e-9)
        @test all(c.contrast[z .> 0] .≈ valais_model_block(maps).Rho[z .> 0] .- 2670)
    end

    # Downloads data (swisstopo, GFZ, figshare, Spada et al.) -> opt-in: GVW_ONLINE_TESTS=true
    if get(ENV, "GVW_ONLINE_TESTS", "false") == "true"
        @testset "online: build model" begin
            r = valais_region(E = (2590.0, 2600.0), N = (1115.0, 1125.0), z = (-60.0, 4.0))   # Sion
            res = build_valais_model(r; dx = 0.5, dx_surface = 0.25, dz_fine = 0.05, morcles = false, write = false)
            P = res.model.fields.Phases
            @test PHASES.quaternary in P && PHASES.mantle in P
            @test maximum(res.surface.fields.QuaternaryThickness) > 0.3      # Rhône valley fill near Sion
            @test minimum(res.model.fields.Vs[P .== PHASES.quaternary]) < 0.5
            # a block built on its own = that part of the model
            maps = valais_model_maps(r; dx = 0.5, dz_fine = 0.05, morcles = false)
            part = valais_model_block(maps, 5:12, 3:20)
            @test maps.z == res.z && part.Phases == P[5:12, 3:20, :] && isequal(part.Vs, res.model.fields.Vs[5:12, 3:20, :])
        end
    end
end
