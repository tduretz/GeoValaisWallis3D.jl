# Flexural isostasy: the crustal root that supports the topography, its gravity, and the isostatic residual anomaly.

const SRTM15_TILE = "N30E000"
const SRTM15_URL =
    "https://oceania.generic-mapping-tools.org/server/earth/earth_relief/earth_relief_01m_p/$(SRTM15_TILE).earth_relief_01m_p.jp2"
const SRTM15_SCALE = 0.5            # the GMT tiles store Int16 = 2 × elevation [m]
const RHO_WATER = 1030.0

"""
    download_relief_srtm15(; force = false) -> path

Download the 1 arc-minute SRTM15+ v2.6 relief (Tozer et al., 2019) for 0–30°E, 30–60°N (one
JPEG 2000 tile of the GMT data server, 2.5 MB) to `data/raw/`. Values are stored as Int16 =
2 × elevation [m]; [`fetch_regional_relief`](@ref) applies the scale.
"""
function download_relief_srtm15(; force = false)
    mkpath(datadir("raw"))
    file = datadir("raw", "earth_relief_01m_p_$(SRTM15_TILE).jp2")
    if force || !isfile(file)
        @info "Downloading SRTM15+ 1' relief tile $(SRTM15_TILE) from the GMT data server ..."
        Downloads.download(SRTM15_URL, file)
    end
    return file
end

"""
    fetch_regional_relief(r = valais_region(); margin = 300.0, dx = 2.0) -> (x, y, z)

Topography and bathymetry around the model region from SRTM15+ ([`download_relief_srtm15`](@ref)),
on an LV95 grid that extends `margin` km beyond `r` on every side, at spacing `dx` km (block
average). The flexural response of the Alpine plate reaches several hundred km, much farther than
the model box. Returns cell-centre coordinates `x`, `y` (km) and elevation `z` (km, negative at
sea). Cached as a GeoTIFF in `data/raw/`.
"""
function fetch_regional_relief(r::ValaisRegion = valais_region(); margin = 300.0, dx = 2.0)
    src = download_relief_srtm15()
    rr = ValaisRegion(E = (r.E[1] - margin, r.E[2] + margin), N = (r.N[1] - margin, r.N[2] + margin), z = r.z)
    file = datadir("raw", "srtm15_$(_region_tag(rr, dx)).tif")
    if !isfile(file)
        @info "Warping SRTM15+ to LV95 (dx = $(dx) km, margin $(margin) km) ..."
        opts = string.(["-s_srs", "EPSG:4326", "-t_srs", "EPSG:2056",
                        "-te", rr.E[1] * 1e3, rr.N[1] * 1e3, rr.E[2] * 1e3, rr.N[2] * 1e3,
                        "-tr", dx * 1e3, dx * 1e3, "-r", "average", "-ot", "Float32",
                        "-of", "GTiff", "-co", "COMPRESS=DEFLATE"])
        AG.read(src) do ds
            AG.gdalwarp([ds], opts; dest = file) do _ end
        end
    end
    x, y, z = _read_lv95_raster(file)
    any(isnan, z) && error("SRTM15+ tile $(SRTM15_TILE) does not cover the regional box; reduce `margin`")
    return x, y, z .* (SRTM15_SCALE / 1e3)
end

# mirror the grid on both axes, so that the FFT sees a periodic field without jumps at the edges
_mirror(A) = [A A[:, end:-1:1]; A[end:-1:1, :] A[end:-1:1, end:-1:1]]

# |k|² of the FFT of an (nx, ny) grid of spacing dx (any length unit; k in rad per that unit)
function _k2(nx, ny, dx)
    kx = 2π .* FFTW.fftfreq(nx, 1 / dx); ky = 2π .* FFTW.fftfreq(ny, 1 / dx)
    return kx .^ 2 .+ (ky') .^ 2
end

"""
    flexural_root(z, dx; Te = 30.0, rho_c = 2670.0, drho = 400.0, rho_w = 1030.0, E = 1e11, nu = 0.25, g = 9.81)
        -> w

Deflection `w` (km, positive downward) of the Moho under the topographic load `z` (km; regular
grid of spacing `dx` km), for a thin elastic plate of effective elastic thickness `Te` (km) over
an inviscid mantle. The load is `rho_c * z` on land and `(rho_c - rho_w) * z` at sea (z < 0); the
root has the density contrast `drho` with the mantle. In the Fourier domain

    w(k) = (rho_c / drho) * z(k) / (1 + D k⁴ / (drho g)),   D = E Te³ / 12(1 − ν²).

`Te = 0` gives Airy isostasy, `w = (rho_c / drho) z`. The grid is mirrored on both axes before the FFT.
"""
function flexural_root(z, dx; Te = 30.0, rho_c = 2670.0, drho = 400.0, rho_w = RHO_WATER, E = 1e11, nu = 0.25, g = 9.81)
    load = ifelse.(z .< 0, z .* ((rho_c - rho_w) / rho_c), z)       # km of rock-equivalent load
    A = _mirror(Float64.(load))
    D = E * (Te * 1e3)^3 / (12 * (1 - nu^2))
    k4 = _k2(size(A)..., dx * 1e3) .^ 2                               # rad² m⁻² squared
    W = real(FFTW.ifft(FFTW.fft(A) .* ((rho_c / drho) ./ (1 .+ D .* k4 ./ (drho * g)))))
    return W[1:size(z, 1), 1:size(z, 2)]
end

"""
    parker_gz(w, dx; drho = 400.0, z0 = 32.0, nterms = 4) -> gz

Vertical attraction [mGal] at the level z = 0 of a density interface at depth `z0 + w` (km; `w`
positive downward, regular grid of spacing `dx` km), with density `drho` (kg/m³) more below the
interface than above it, relative to a flat interface at depth `z0`. Parker's (1973) series:

    F[gz] = 2πG drho exp(−|k| z0) Σₙ |k|ⁿ⁻¹/n! F[(−w)ⁿ],  n = 1 … nterms.

A root (`w > 0`, light crust in place of mantle) gives a negative anomaly; a uniform `w` gives the
Bouguer slab `−2πG drho w`. The grid is mirrored on both axes before the FFT.
"""
function parker_gz(w, dx; drho = 400.0, z0 = 32.0, nterms = 4)
    h = _mirror(-Float64.(w)) .* 1e3                                    # interface height above z0 [m]
    k = sqrt.(_k2(size(h)..., dx * 1e3))
    S = zeros(ComplexF64, size(h))
    for n in 1:nterms
        S .+= (k .^ (n - 1) ./ factorial(n)) .* FFTW.fft(h .^ n)
    end
    gz = real(FFTW.ifft(2π * G_NEWTON * drho .* exp.(-k .* (z0 * 1e3)) .* S)) .* 1e5
    return gz[1:size(w, 1), 1:size(w, 2)]
end

# bilinear interpolation of a regular grid (xg, yg ascending) at the points (x[i], y[j])
function _bilinear(xg, yg, A, x, y)
    out = fill(NaN, length(x), length(y))
    dxg = xg[2] - xg[1]; dyg = yg[2] - yg[1]
    for (j, yj) in enumerate(y), (i, xi) in enumerate(x)
        fx = (xi - xg[1]) / dxg + 1; fy = (yj - yg[1]) / dyg + 1
        (1 <= fx <= length(xg) && 1 <= fy <= length(yg)) || continue
        i0 = min(floor(Int, fx), length(xg) - 1); j0 = min(floor(Int, fy), length(yg) - 1)
        a = fx - i0; b = fy - j0
        out[i, j] = (1 - a) * (1 - b) * A[i0, j0] + a * (1 - b) * A[i0 + 1, j0] +
                    (1 - a) * b * A[i0, j0 + 1] + a * b * A[i0 + 1, j0 + 1]
    end
    return out
end

"""
    isostatic_residual(r = valais_region(); Te = 30.0, z0 = 32.0, rho_c = RHO_BOUGUER, drho = 400.0, dx = 0.25,
                       margin = 300.0, dx_regional = 2.0, nterms = 4, radius = 5.0, maxdist = 5.0)
        -> (; x, y, Te, z0, bouguer, bouguer500k, groot, residual, residual500k, moho_flex, moho_spada, regional)

Isostatic residual gravity anomaly of the model region, for a plate of effective elastic
thickness `Te` (km; 0 = Airy):

1. the regional topography ([`fetch_regional_relief`](@ref), `margin` km around `r`, spacing
   `dx_regional` km) loads the plate with density `rho_c` (the reduction density of the Swiss
   Bouguer anomalies by default), and [`flexural_root`](@ref) gives the Moho deflection `w`;
2. [`parker_gz`](@ref) gives the attraction `groot` of the root at sea level, with density contrast
   `drho` below a reference Moho at depth `z0` (the crustal thickness under sea-level topography);
3. `residual = bouguer − groot` on the surface grid of the model (spacing `dx` km); the Bouguer
   anomaly is interpolated from the Gravimetric Atlas points as in [`gravity_maps`](@ref)
   (`radius`, `maxdist`), and `residual500k` uses the 1:500 000 contours instead.

A topography in isostatic balance at the scale of the plate has a residual near zero; mass
excesses (e.g. the Ivrea body) or deficits that the topography does not account for remain.
`moho_flex = −(z0 + w)` is the Moho elevation (km) that the flexure predicts, and `moho_spada`
the European Moho of Spada et al. (2013) on the same grid, for comparison. `regional` holds the
regional grids (`x`, `y`, `topo`, `w`, `groot`). All elevations in km, anomalies in mGal.
"""
function isostatic_residual(r::ValaisRegion = valais_region(); Te = 30.0, z0 = 32.0, rho_c = RHO_BOUGUER, drho = 400.0,
                            dx = 0.25, margin = 300.0, dx_regional = 2.0, nterms = 4, radius = 5.0, maxdist = 5.0)
    xr, yr, zr = fetch_regional_relief(r; margin = margin, dx = dx_regional)
    w = flexural_root(zr, dx_regional; Te = Te, rho_c = rho_c, drho = drho)
    gr = parker_gz(w, dx_regional; drho = drho, z0 = z0, nterms = nterms)
    x = collect(r.E[1] + dx / 2:dx:r.E[2]); y = collect(r.N[1] + dx / 2:dx:r.N[2])
    atlas = fetch_gravity_atlas(r)
    c500 = fetch_bouguer_500k(r)
    bouguer = interpolate_scattered(atlas.E, atlas.N, atlas.bouguer, x, y; radius = radius, maxdist = maxdist)
    bouguer500k = interpolate_scattered(c500.E, c500.N, c500.bouguer, x, y; radius = radius, maxdist = maxdist)
    groot = _bilinear(xr, yr, gr, x, y)
    moho_flex = .-(z0 .+ _bilinear(xr, yr, w, x, y))
    Em, Nm, zm = read_moho_spada(1)
    moho_spada = interpolate_scattered(Em, Nm, zm, x, y; radius = 7.5)
    return (; x, y, Te, z0, bouguer, bouguer500k, groot, residual = bouguer .- groot, residual500k = bouguer500k .- groot,
            moho_flex, moho_spada, regional = (; x = xr, y = yr, topo = zr, w, groot = gr))
end

"""
    write_isostasy_paraview(iso, outdir = datadir("output"); lift = 0.02)

Write the result of [`isostatic_residual`](@ref) for ParaView:
- `valais_isostasy.vts`: the topographic surface (raised by `lift` km) with `Bouguer_mGal`,
  `Bouguer500k_mGal`, `RootGravity_mGal`, `IsostaticResidual_mGal`, `IsostaticResidual500k_mGal`;
- `valais_moho_flexural.vts`: the Moho predicted by the flexure, at its depth, with
  `MohoFlexural_km`, `MohoSpada_km` and `FlexuralMinusSpada_km`.
"""
function write_isostasy_paraview(iso, outdir = datadir("output"); lift = 0.02)
    mkpath(outdir)
    _, _, topo = fetch_topography(ValaisRegion(E = (iso.x[1] - (iso.x[2] - iso.x[1]) / 2, iso.x[end] + (iso.x[2] - iso.x[1]) / 2),
                                               N = (iso.y[1] - (iso.y[2] - iso.y[1]) / 2, iso.y[end] + (iso.y[2] - iso.y[1]) / 2));
                                  dx = iso.x[2] - iso.x[1])
    X, Y, Z = xyz_grid(iso.x, iso.y, 0.0)
    s(a) = reshape(Float64.(a), size(X))
    Z[:, :, 1] .= replace(topo, NaN => 0.0) .+ lift
    write_paraview(CartData(X, Y, copy(Z), (Bouguer_mGal = s(iso.bouguer), Bouguer500k_mGal = s(iso.bouguer500k),
                                            RootGravity_mGal = s(iso.groot), IsostaticResidual_mGal = s(iso.residual),
                                            IsostaticResidual500k_mGal = s(iso.residual500k))),
                   joinpath(outdir, "valais_isostasy"))
    Z[:, :, 1] .= iso.moho_flex
    write_paraview(CartData(X, Y, Z, (MohoFlexural_km = s(iso.moho_flex), MohoSpada_km = s(iso.moho_spada),
                                      FlexuralMinusSpada_km = s(iso.moho_flex .- iso.moho_spada))),
                   joinpath(outdir, "valais_moho_flexural"))
    return outdir
end
