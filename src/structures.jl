# Bedding, schistosity, fault and dyke orientations measured in the field: the planar structures of swisstopo GeoCover
# (the vector version of the Geological Atlas of Switzerland 1:25 000).

const GEOCOVER_ITEMS = "https://data.geo.admin.ch/api/stac/v1/collections/ch.swisstopo.geologie-geocover/items?limit=100"

# GeoCover KIND (French data model) -> kind of plane
const GEOCOVER_PLANES = Dict("orientation des couches" => "bedding",
                             "orientation d'une schistosité" => "schistosity",
                             "orientation d'une couche ou d'une schistosité" => "bedding or schistosity",
                             "orientation d'un plan de faille" => "fault",
                             "orientation d'un filon" => "dyke")
const GEOCOVER_POLARITY = Dict("normale" => "normal", "renversée" => "overturned")

"""
    PLANE_KINDS

The kinds of planes returned by [`geocover_planes`](@ref): `"bedding"`, `"schistosity"`, `"bedding or schistosity"`,
`"fault"`, `"dyke"`.
"""
const PLANE_KINDS = ["bedding", "schistosity", "bedding or schistosity", "fault", "dyke"]

# GET a small text resource, retried. With the curl command line: the data.geo.admin.ch STAC API can take 30 s or more
# before it sends the first byte, longer than Downloads.jl waits, and is sometimes unavailable for a while.
function _get_text(url; tries = 4, wait = 15)
    for k in 1:tries
        try
            return read(`curl -sS -f -m 300 $url`, String)
        catch e
            k == tries && rethrow()
            @warn "request to $(url) failed; retrying in $(wait) s"
            sleep(wait)
        end
    end
end

# The GeoPackage archives of the GeoCover sheets whose bounding box (lon/lat) meets `bb` = (lon0, lat0, lon1, lat1).
# The whole item list is paged through (3 pages) and filtered here: the API often answers a bbox query with 503.
function _geocover_sheets(bb)
    hrefs = String[]
    url = GEOCOVER_ITEMS
    while url !== nothing
        json = _get_text(url)
        for m in eachmatch(r"\"id\"\s*:\s*\"geologie-geocover_(\d+)\".*?\"bbox\"\s*:\s*\[([^\]]+)\]"s, json)
            b = parse.(Float64, split(m[2], ','))
            (b[3] < bb[1] || b[1] > bb[3] || b[4] < bb[2] || b[2] > bb[4]) && continue
            h = match(Regex("\"href\"\\s*:\\s*\"([^\"]+geologie-geocover_$(m[1])_2056\\.gpkg\\.zip)\""), json)
            h === nothing || push!(hrefs, h[1])
        end
        nx = match(r"\{[^{}]*\"rel\"\s*:\s*\"next\"[^{}]*\}", json)
        url = nx === nothing ? nothing : String(match(r"\"href\"\s*:\s*\"([^\"]+)\"", nx.match)[1])
    end
    return unique(hrefs)
end

"""
    download_geocover(r = valais_region(); force = false) -> Vector{String}

Download the GeoCover sheets (Geological Atlas of Switzerland 1:25 000, vector data, swisstopo
`ch.swisstopo.geologie-geocover`, OGD) whose extent meets the region `r`, to `data/raw/geocover/`, and return the paths
of their GeoPackages (French data model, LV95). For the default region: 57 sheets, 550 MB to download, 610 MB on
disk (the full coverage of Switzerland is 1.9 GB).
"""
function download_geocover(r::ValaisRegion = valais_region(); force = false)
    dir = datadir("raw", "geocover"); mkpath(dir)
    lon, lat = lv95_to_lonlat([r.E[1], r.E[2], r.E[1], r.E[2]], [r.N[1], r.N[1], r.N[2], r.N[2]])
    hrefs = _geocover_sheets((minimum(lon), minimum(lat), maximum(lon), maximum(lat)))
    paths = String[]
    for href in hrefs
        sheet = match(r"geocover_(\d+)_2056", href)[1]
        sdir = joinpath(dir, sheet)
        gpkg = isdir(sdir) ? filter(endswith(".gpkg"), readdir(sdir; join = true)) : String[]
        if force || isempty(gpkg)
            zip = joinpath(dir, basename(href))
            @info "Downloading GeoCover sheet $(sheet) ..."
            Downloads.download(String(href), zip * ".part"); mv(zip * ".part", zip; force = true)
            mkpath(sdir)
            # the archives hold GPKG\de\<sheet>.gpkg and GPKG\fr\<sheet>.gpkg, with backslashes as separators
            # (unzip warns, exit code 1): keep the French one
            run(pipeline(ignorestatus(`unzip -q -o -j $zip "GPKG\\\\fr\\\\*" -d $sdir`); stderr = devnull))
            rm(zip)
            gpkg = filter(endswith(".gpkg"), readdir(sdir; join = true))
            isempty(gpkg) && error("download_geocover: no French GeoPackage in sheet $(sheet)")
        end
        push!(paths, only(gpkg))
    end
    @info "GeoCover: $(length(paths)) sheets meet the region"
    return paths
end

"""
    geocover_planes(r = valais_region(); margin = 0, kinds = PLANE_KINDS, paths = download_geocover(r)) -> NamedTuple

The planar structures of GeoCover (layer `Planar_Structures_PT`) inside the region `r` enlarged by `margin` km, one
entry per measurement (duplicates across sheets removed): `E`, `N` (LV95, km), `dipdir` (dip direction, degrees from
north), `dip` (degrees), `kind` (one of [`PLANE_KINDS`](@ref)), `polarity` (`"normal"`, `"overturned"` or `"unknown"`;
for bedding) and `sheet` (the GeoPackage file name). Measurements without a valid orientation are skipped, and so
are the sheets without planar structures (in the default region: Mürren, Finsteraarhorn, Ulrichen).

GeoCover's `AZIMUTH` is the **dip direction**, not the strike: where the topographic slope equals the dip, the slope
faces the `AZIMUTH` direction far more often than chance and is least often at 90° from it (checked over the Swiss Alps
on the swissALTI3D slopes at 12 518 bedding measurements).
"""
function geocover_planes(r::ValaisRegion = valais_region(); margin = 0, kinds = PLANE_KINDS, paths = download_geocover(r))
    E = Float64[]; N = Float64[]; dipdir = Float64[]; dip = Float64[]; kind = String[]; polarity = String[]; sheet = String[]
    seen = Set{String}(); empty = String[]
    for p in paths
        AG.read(p) do ds
            if !any(AG.getname(AG.getlayer(ds, i)) == "Planar_Structures_PT" for i in 0:AG.nlayer(ds)-1)
                push!(empty, basename(p)); return
            end
            for f in AG.getlayer(ds, "Planar_Structures_PT")
                k = get(GEOCOVER_PLANES, something(AG.getfield(f, "KIND"), ""), "")
                k in kinds || continue
                az = AG.getfield(f, "AZIMUTH"); dp = AG.getfield(f, "DIP")
                (az === missing || dp === missing || isnothing(az) || isnothing(dp)) && continue
                (0 <= az <= 360 && 0 <= dp <= 90) || continue
                g = AG.getgeom(f)
                pt = startswith(string(AG.getgeomtype(g)), "wkbMultiPoint") ? AG.getgeom(g, 0) : g
                e, n = AG.getx(pt, 0) / 1e3, AG.gety(pt, 0) / 1e3
                _inside(e, n, r, margin) || continue
                id = something(AG.getfield(f, "UUID"), "$(e)_$(n)_$(az)_$(dp)")
                id in seen && continue
                push!(seen, id)
                push!(E, e); push!(N, n); push!(dipdir, mod(Float64(az), 360.0)); push!(dip, Float64(dp)); push!(kind, k)
                push!(polarity, get(GEOCOVER_POLARITY, something(AG.getfield(f, "MPLA_POLARITY"), ""), "unknown"))
                push!(sheet, basename(p))
            end
        end
    end
    isempty(empty) || @info "GeoCover sheets without planar structures: $(join(empty, ", "))"
    return (; E, N, dipdir, dip, kind, polarity, sheet)
end

"""
    plane_vectors(dipdir, dip) -> (pole, dipvec)

Unit vectors of a plane given by its dip direction and dip (degrees), in (east, north, up) coordinates, i.e. the axes of
the model: the upward normal `pole` and the down-dip direction `dipvec`.
"""
function plane_vectors(dipdir, dip)
    a, d = deg2rad(dipdir), deg2rad(dip)
    dipvec = (cos(d) * sin(a), cos(d) * cos(a), -sin(d))
    pole = (sin(d) * sin(a), sin(d) * cos(a), cos(d))
    return pole, dipvec
end

"""
    write_planes_paraview(s, x, y, topo, outdir = datadir("output"); lift = 0.02)

Write the planes of [`geocover_planes`](@ref) as `valais_planes.vtu`: points on the topographic surface `topo` (km) of
the grid `x`, `y` (nearest node, raised by `lift` km), with fields `DipDirection`, `Dip`, `Kind` (index in
[`PLANE_KINDS`](@ref)), `Overturned` (1, 0, or NaN if unknown) and the vectors `Pole` and `DipVector` (east, north, up),
e.g. for ParaView's *Glyph* filter (a disc oriented by `Pole` draws the plane).
"""
function write_planes_paraview(s, x, y, topo, outdir = datadir("output"); lift = 0.02)
    mkpath(outdir)
    near(v, c) = clamp(round(Int, (c - v[1]) / (v[2] - v[1])) + 1, 1, length(v))
    z = [topo[near(x, e), near(y, n)] + lift for (e, n) in zip(s.E, s.N)]
    vs = plane_vectors.(s.dipdir, s.dip)
    P = first.(vs); D = last.(vs)
    fields = (DipDirection = s.dipdir, Dip = s.dip, Kind = Float64.(indexin(s.kind, PLANE_KINDS)),
              Overturned = [p == "overturned" ? 1.0 : p == "normal" ? 0.0 : NaN for p in s.polarity],
              Pole = (getindex.(P, 1), getindex.(P, 2), getindex.(P, 3)),
              DipVector = (getindex.(D, 1), getindex.(D, 2), getindex.(D, 3)))
    write_paraview(CartData(s.E, s.N, z, fields), joinpath(outdir, "valais_planes"); PointsData = true)
    return nothing
end
