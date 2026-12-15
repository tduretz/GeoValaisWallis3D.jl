const SWISSBEDROCK_URL(E, N) =
    "https://data.geo.admin.ch/ch.swisstopo.geologie-swissbedrock/geologie-swissbedrock_$(E)-$(N)/geologie-swissbedrock_$(E)-$(N)_10_2056.tif"

"""
    fetch_swissbedrock(r::ValaisRegion = valais_region(); dx = 0.05, cache = true)
        -> (x, y, bem, tmud)

swisstopo **swissBEDROCK** (Release 1, Aug. 2025; 10 m, LV95) on the region `r` at spacing `dx` (km):
- `bem`  : bedrock elevation model (km a.s.l.)
- `tmud` : thickness of unconsolidated (Quaternary) deposits (km)

swissBEDROCK only contains values where unconsolidated deposits exist (valleys, basins); bare
bedrock is "no data". Here no-data TMUD is therefore treated as **0** (inside a tile) *before*
averaging, so that coarse cells give the correct mean thickness; `bem` is averaged over valid
pixels only (NaN where no deposits). Tiles that do not exist (outside Switzerland) give NaN.

swissBEDROCK comes as 10 km × 10 km tiles of 11 pixel-interleaved bands (~46 MB each). Each tile
is read once, reduced to bands 1–2 block-averaged at `tile_dx` (default 50 m), and cached in
`data/raw/swissbedrock/` (the first call for the whole of Valais transfers ~5 GB and takes
~10 min). Same grid as [`fetch_topography`](@ref) for equal `r` and `dx`.
"""
function fetch_swissbedrock(r::ValaisRegion = valais_region(); dx = 0.05, tile_dx = 0.05, cache = true)
    tiledir = datadir("raw", "swissbedrock")
    mkpath(tiledir)
    file = datadir("raw", "swissbedrock_$(_region_tag(r, dx)).tif")
    if !(cache && isfile(file))
        tiles = [(E, N) for E in 10 * fld(Int(floor(r.E[1])), 10):10:Int(ceil(r.E[2])) - 1
                        for N in 10 * fld(Int(floor(r.N[1])), 10):10:Int(ceil(r.N[2])) - 1]
        @info "swissBEDROCK: $(length(tiles)) candidate tiles (cached in $(tiledir))"
        done = Threads.Atomic{Int}(0)
        files = Vector{Union{Nothing,String}}(nothing, length(tiles))
        Threads.@threads for k in eachindex(tiles)
            E, N = tiles[k]
            f = joinpath(tiledir, "swissbedrock_v2_$(E)-$(N)_$(round(Int, tile_dx * 1000))m.tif")
            missingflag = f * ".missing"
            if isfile(f)
                files[k] = f
            elseif !isfile(missingflag)
                url = SWISSBEDROCK_URL(E, N)
                resp = Downloads.request(url; method = "HEAD", throw = false)
                if resp isa Downloads.Response && resp.status == 404
                    touch(missingflag)       # tile does not exist (outside Switzerland)
                else
                    tmp = f * ".part"
                    AG.read("/vsicurl/" * url) do ds
                        _reduce_bedrock_tile(ds, tmp, tile_dx)
                    end
                    mv(tmp, f; force = true)
                    files[k] = f
                end
            end
            n = Threads.atomic_add!(done, 1) + 1
            n % 10 == 0 && @info "  swissBEDROCK tiles: $(n)/$(length(tiles))"
        end
        avail = filter(!isnothing, files)
        @info "swissBEDROCK: mosaicking $(length(avail)) tiles"
        dss = [AG.read(f) for f in avail]
        try
            AG.gdalbuildvrt(dss, ["-srcnodata", "-9999", "-vrtnodata", "-9999"]) do vrt
                AG.gdaltranslate(vrt, _window_opts(r, dx); dest = file) do _ end
            end
        finally
            foreach(AG.destroy, dss)
        end
    end
    x, y, bem = _read_lv95_raster(file; band = 1)
    _, _, tmud = _read_lv95_raster(file; band = 2)
    return x, y, bem ./ 1e3, tmud ./ 1e3
end

# Geotransform of a dataset. ArchGDAL (up to 0.10.12) hands GDAL a bare pointer to the vector, so the vector is kept alive
# here: a temporary one can be optimised away (Julia 1.13), and the dataset then keeps GDAL's default geotransform.
_setgeotransform!(ds, gt::Vector{Float64}) = GC.@preserve gt AG.setgeotransform!(ds, gt)

# Block-average bands 1 (BEM, NaN-skipping) and 2 (TMUD, no data -> 0) of a 10 m swissBEDROCK
# tile to `tile_dx` (km) and write a 2-band Float32 GeoTIFF (nodata = -9999).
function _reduce_bedrock_tile(ds, dest, tile_dx)
    gt = AG.getgeotransform(ds)
    f = round(Int, tile_dx * 1e3 / gt[2])
    nd1 = AG.getnodatavalue(AG.getband(ds, 1)); nd2 = AG.getnodatavalue(AG.getband(ds, 2))
    bem = Float64.(AG.read(AG.getband(ds, 1))); tmud = Float64.(AG.read(AG.getband(ds, 2)))
    valid = bem .!= nd1
    tmud[tmud .== nd2] .= 0.0
    nx, ny = size(bem) .÷ f
    B = fill(-9999.0f0, nx, ny); T = fill(-9999.0f0, nx, ny)
    for j in 1:ny, i in 1:nx
        I = (i-1)*f+1:i*f; J = (j-1)*f+1:j*f
        v = @view valid[I, J]
        nv = count(v)
        nv > 0 && (B[i, j] = Float32(sum(bem[I, J][v]) / nv))
        T[i, j] = Float32(sum(@view tmud[I, J]) / f^2)
    end
    AG.create(dest; driver = AG.getdriver("GTiff"), width = nx, height = ny, nbands = 2,
              dtype = Float32, options = ["COMPRESS=DEFLATE"]) do out
        _setgeotransform!(out, [gt[1], gt[2] * f, 0.0, gt[4], 0.0, gt[6] * f])
        AG.setproj!(out, AG.getproj(ds))
        for (b, a) in ((1, B), (2, T))
            band = AG.getband(out, b)
            AG.setnodatavalue!(band, -9999.0)
            AG.write!(band, a)
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------------
# Synthetic Quaternary fill where swissBEDROCK has no data
# ---------------------------------------------------------------------------------------------------------------------

# swissBEDROCK (Release 1) ends in the Rhône valley at E ≈ 2634.3 km, just east of Visp, with 250–320 m of fill in the
# last section: the plain from Visp to Brig and the valley above have no data. The synthetic fill is made in this area.
const SYNTHETIC_FILL_AREA = (E = (2634.3, 2700.0), N = (1120.0, 1140.0))
# thickness H(d) = Hmax (1 − exp(−d / L)) at the distance d (km) from the edge of the valley floor: least-squares fit to
# swissBEDROCK in the Rhône plain from Sierre to Visp (E 2610–2633.5, 10 326 cells of 50 m; rms misfit 87 m)
const SYNTHETIC_FILL_PROFILE = (Hmax = 0.43, L = 0.26)

"""
    synthetic_quaternary_fill(x, y; area = SYNTHETIC_FILL_AREA, Hmax = 0.43, L = 0.26, slope_max = 5.0, taper = 3.0,
                              cache = true) -> Matrix (km)

A **synthetic** thickness of the Quaternary fill on the LV95 grid `x`, `y` (km), where swissBEDROCK has no data although
the valley is filled: swissBEDROCK (Release 1) ends in the Rhône valley at E ≈ 2634.3 km, just east of Visp, with
250–320 m of fill in its last section, and has no data on the plain from Visp to Brig. Zero outside the synthetic fill.

In `area` (LV95 km, default E 2634.3–2700, N 1120–1140), the cells of the valley floor without swissBEDROCK fill, and
connected to the swissBEDROCK fill through the valley floor, get
the thickness `Hmax (1 − exp(−d / L))`, `d` the distance (km) to the edge of the valley floor. The valley floor is the
Quaternary of the tectonic map (1:500 000) with a slope below `slope_max` degrees, together with the swissBEDROCK fill, so
that the profile continues across the end of swissBEDROCK. `Hmax` = 0.43 km and `L` = 0.26 km are the least-squares fit
to swissBEDROCK in the Rhône plain from Sierre to Visp (rms misfit 87 m).

At the end of swissBEDROCK, the valley is shallower than this profile (in the last 700 m of data, the fill is on average
0.54 times the profile on the same cells). So that the fill does not jump there, the profile is scaled by that ratio at
the western edge of `area` and recovers linearly to the full profile over `taper` km to the east.

The fill is computed once at 50 m (cached in `data/raw/`) and averaged over the cells of `x`, `y`. The models put it in
the phase `PHASES.synthetic_quaternary` (9), not `PHASES.quaternary` (1), so that it is never mistaken for data (see
`synthetic_fill` in [`valais_model_maps`](@ref)).
"""
function synthetic_quaternary_fill(x, y; area = SYNTHETIC_FILL_AREA, Hmax = SYNTHETIC_FILL_PROFILE.Hmax,
                                   L = SYNTHETIC_FILL_PROFILE.L, slope_max = 5.0, taper = 3.0, cache = true)
    xf, yf, S = _synthetic_fill_50m(area, Hmax, L, slope_max, taper; cache)
    return _block_mean(xf, yf, S, x, y)
end

function _synthetic_fill_50m(area, Hmax, L, slope_max, taper; cache = true)
    dx = 0.05
    tag = join(string.(round.((area.E..., area.N..., Hmax, L, slope_max, taper), digits = 3)), "_")
    file = datadir("raw", "synthetic_fill_$(tag).jls")
    cache && isfile(file) && return deserialize(file)
    # the area and 3 km around it, to measure the width of the valley across the end of swissBEDROCK
    r = ValaisRegion(E = (area.E[1] - 3, area.E[2] + 3), N = (area.N[1] - 3, area.N[2] + 3))
    xf, yf, topo = fetch_topography(r; dx)
    _, _, _, q = fetch_swissbedrock(r; dx)
    q = replace(q, NaN => 0.0)
    quat = tectonic_map_on_grid(xf, yf).quaternary
    flat = _slope_degrees(topo, dx) .< slope_max
    valley = (quat .& flat) .| (q .> 0)
    # only the valley floor connected to the swissBEDROCK fill (not the isolated flat Quaternary of the slopes)
    linked = _connected_to(valley, q .> 0)
    target = [area.E[1] <= xf[i] <= area.E[2] && area.N[1] <= yf[j] <= area.N[2] && linked[i, j] && q[i, j] <= 0
              for i in eachindex(xf), j in eachindex(yf)]
    S = _synthetic_thickness(valley, target, dx; Hmax, L)
    # taper: scaled to the last 700 m of swissBEDROCK at the edge of the area, the full profile `taper` km east of it
    full = _synthetic_thickness(valley, valley, dx; Hmax, L)
    last = [area.E[1] - 0.7 <= xf[i] < area.E[1] && q[i, j] > 0 for i in eachindex(xf), j in eachindex(yf)]
    c = any(last) ? clamp(mean(q[last]) / mean(full[last]), 0.1, 1.0) : 1.0
    for j in eachindex(yf), i in eachindex(xf)
        S[i, j] *= taper > 0 ? c + (1 - c) * clamp((xf[i] - area.E[1]) / taper, 0.0, 1.0) : 1.0
    end
    @info "Synthetic Quaternary fill: scaled by $(round(c, digits = 2)) at the end of swissBEDROCK, full profile $(taper) km east of it"
    mkpath(datadir("raw")); serialize(file, (xf, yf, S))
    return xf, yf, S
end

# the cells of the mask `m` connected (4-neighbours, within `m`) to a cell of `seed`
function _connected_to(m, seed)
    out = falses(size(m)); stack = Tuple{Int,Int}[]
    for c in CartesianIndices(m)
        m[c] && seed[c] && (out[c] = true; push!(stack, Tuple(c)))
    end
    nx, ny = size(m)
    while !isempty(stack)
        i, j = pop!(stack)
        for (a, b) in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))
            (1 <= a <= nx && 1 <= b <= ny && m[a, b] && !out[a, b]) || continue
            out[a, b] = true; push!(stack, (a, b))
        end
    end
    return out
end

# thickness Hmax (1 − exp(−d / L)) in the `target` cells, d the distance to the nearest cell outside `valley`
function _synthetic_thickness(valley, target, dx; Hmax, L)
    d = _distance_outside(valley, dx)
    return [target[c] ? Hmax * (1 - exp(-d[c] / L)) : 0.0 for c in CartesianIndices(valley)]
end

# distance (km) from each cell of the mask `m` to the nearest cell outside it (outside the grid counts as outside the
# mask), by a two-pass chamfer transform with steps dx and dx √2; 0 outside the mask
function _distance_outside(m, dx)
    nx, ny = size(m)
    d = [m[i, j] ? Inf : 0.0 for i in 1:nx, j in 1:ny]
    a, b = dx, dx * sqrt(2)
    g(i, j) = (1 <= i <= nx && 1 <= j <= ny) ? d[i, j] : 0.0
    for j in 1:ny, i in 1:nx
        m[i, j] && (d[i, j] = min(d[i, j], g(i - 1, j) + a, g(i, j - 1) + a, g(i - 1, j - 1) + b, g(i + 1, j - 1) + b))
    end
    for j in ny:-1:1, i in nx:-1:1
        m[i, j] && (d[i, j] = min(d[i, j], g(i + 1, j) + a, g(i, j + 1) + a, g(i + 1, j + 1) + b, g(i - 1, j + 1) + b))
    end
    return d
end

function _slope_degrees(z, dx)
    nx, ny = size(z); s = fill(90.0, nx, ny)
    for j in 2:ny-1, i in 2:nx-1
        s[i, j] = atand(hypot((z[i+1, j] - z[i-1, j]) / (2dx), (z[i, j+1] - z[i, j-1]) / (2dx)))
    end
    return s
end

# mean of the raster A (uniform cell centres xf, yf) over each cell of the grid x, y: the raster cells whose centres lie
# in the cell (the nearest one if the grid is finer than the raster); 0 outside the raster
function _block_mean(xf, yf, A, x, y)
    d = xf[2] - xf[1]
    hx = length(x) > 1 ? abs(x[2] - x[1]) / 2 : 0.0
    hy = length(y) > 1 ? abs(y[2] - y[1]) / 2 : 0.0
    function range_of(v, h, g)
        lo = ceil(Int, (v - h - g[1]) / d + 1 + 1e-9); hi = floor(Int, (v + h - g[1]) / d + 1 + 1e-9)
        lo > hi && (lo = hi = round(Int, (v - g[1]) / d + 1))
        return max(lo, 1):min(hi, length(g))
    end
    out = zeros(length(x), length(y))
    for j in eachindex(y)
        J = range_of(y[j], hy, yf); isempty(J) && continue
        for i in eachindex(x)
            I = range_of(x[i], hx, xf); isempty(I) && continue
            out[i, j] = mean(@view A[I, J])
        end
    end
    return out
end
