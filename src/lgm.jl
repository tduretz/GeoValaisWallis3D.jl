# Ice surface of the Last Glacial Maximum (LGM, ~24 ka): the swisstopo map of Bini et al. (2009) and the field-mapped
# trimlines of Kelly et al. (2004), and the LGM ice thickness above the present topography.

# Bini, A. et al. (2009). Die Schweiz während des letzteiszeitlichen Maximums (LGM), 1:500 000. swisstopo, OGD.
# Vector map: the ice surface in 200 m bands (attribute AdS_Name, e.g. "2400" for 2400–2600 m; "0000" = ice-free), LV03.
const LGM_BINI_URL = "https://data.geo.admin.ch/ch.swisstopo.geologie-eiszeit-lgm/data.zip"

"""
    download_lgm_bini(; force = false) -> path

Download the swisstopo map *Die Schweiz während des letzteiszeitlichen Maximums (LGM)* 1:500 000 (Bini et al. 2009;
`ch.swisstopo.geologie-eiszeit-lgm`, OGD; 4.7 MB) to `data/raw/lgm_bini2009/`, reproject it to LV95 and return the path
of the GeoPackage `LGM500_LV95.gpkg` (layer `LGM500_V`).
"""
function download_lgm_bini(; force = false)
    dir = datadir("raw", "lgm_bini2009"); mkpath(dir)
    gpkg = joinpath(dir, "LGM500_LV95.gpkg")
    (isfile(gpkg) && !force) && return gpkg
    zip = joinpath(dir, "data.zip")
    if force || !isfile(zip)
        @info "Downloading the swisstopo LGM map 1:500 000 (Bini et al. 2009, 4.7 MB) ..."
        Downloads.download(LGM_BINI_URL, zip * ".part"); mv(zip * ".part", zip; force = true)
    end
    run(`unzip -q -o $zip -d $dir`)
    AG.read(joinpath(dir, "LGM500_V.shp")) do src
        AG.gdalvectortranslate([src], ["-t_srs", "EPSG:2056", "-f", "GPKG", "-nln", "LGM500_V", "-overwrite"]; dest = gpkg) do _ end
    end
    return gpkg
end

"""
    lgm_bini_on_grid(x, y; path = download_lgm_bini()) -> Matrix (km)

LGM ice surface of Bini et al. (2009) on the cell-centred LV95 grid `x`, `y` (km): the middle of the mapped 200 m band,
in km a.s.l.; NaN where the map shows no ice (ice-free, or outside the map).

At 1:500 000 the mapped surface follows the topography up to the ridges (the high massifs are drawn as covered, and
nunataks are generalised away), so the band *at* a summit says little about whether it stood above the ice. The surface
of the ice streams in the valleys is well constrained: around the trimlines of Kelly et al. (2004) the Bini surface lies
a median 80 m below the trimline (RMS difference 130 m; see `figures/lgm/make_figure.jl`). Next to high firn basins it can lie several hundred metres above
the trimlines of the valley glaciers (upper Val de Bagnes: ~550 m).
"""
function lgm_bini_on_grid(x, y; path = download_lgm_bini())
    sql = "SELECT *, CASE WHEN AdS_Name = '0000' THEN -1 ELSE CAST(substr(AdS_Name, 1, 4) AS INTEGER) + 100 END AS z " *
          "FROM LGM500_V"
    z = _rasterize(path, nothing, x, y, ["-a", "z", "-dialect", "SQLite", "-sql", sql])
    return [v > 0 ? v / 1e3 : NaN for v in z]
end

"""
    read_trimlines_kelly2004() -> NamedTuple of vectors

The 175 LGM trimlines of Kelly, Buoncristiani & Schlüchter (2004), Table 1, shipped with the package
(`assets/kelly2004_trimlines.csv`, transcribed from the paper): `id`, `location`, `map_name` (Swiss 1:25 000 sheet,
or Italian map), `flag` (`"PO"`: from Porter & Orombelli 1982; `"B"`: as printed in the table, not explained there),
`E`, `N` (LV95, km; the table gives LV03 metres) and `z` (km a.s.l.).

A trimline separates glacially polished bedrock below from frost-shattered bedrock above; Kelly et al. take it as the
elevation of the active LGM ice surface, within a few tens of metres. Trimlines survive mainly on massive crystalline
rock (Aar, Mont Blanc and Aiguilles Rouges massifs, Dent Blanche and Monte Rosa nappes): there are none on the
limestones of the Helvetic nappes north of the Rhône.
"""
function read_trimlines_kelly2004()
    lines = readlines(joinpath(dirname(@__DIR__), "assets", "kelly2004_trimlines.csv"))
    rows = split.(lines[2:end], ',')
    col(k) = getindex.(rows, k)
    return (id = parse.(Int, col(1)), location = String.(col(2)), map_name = String.(col(7)), flag = String.(col(8)),
            E = parse.(Float64, col(9)) ./ 1e3, N = parse.(Float64, col(10)) ./ 1e3, z = parse.(Float64, col(5)) ./ 1e3)
end

"""
    lgm_surface_kelly(x, y; σ = 4.0, rmax = 10.0, rnear = 6.0, nmin = 3, trimlines = read_trimlines_kelly2004())
        -> Matrix (km)

LGM ice surface from the trimlines of Kelly et al. (2004) on the LV95 grid `x`, `y` (km): at each node, the mean of the
trimline elevations within `rmax` km weighted by `exp(-d²/2σ²)`. NaN unless the nearest trimline is within `rnear` km
and at least `nmin` lie within `rmax` km. Distances and `σ` in km.

Leave-one-out at the trimlines (each predicted from the others, default parameters): bias +1 m, RMS error 109 m,
median absolute error 70 m. The surface has no down-valley gradient of its own: at the edge of the coverage it takes
the level of the nearest trimlines.
"""
function lgm_surface_kelly(x, y; σ = 4.0, rmax = 10.0, rnear = 6.0, nmin = 3, trimlines = read_trimlines_kelly2004())
    tE, tN, tz = trimlines.E, trimlines.N, trimlines.z
    out = fill(NaN, length(x), length(y))
    Threads.@threads for j in eachindex(y)
        for i in eachindex(x)
            dmin, n, ws, vs = Inf, 0, 0.0, 0.0
            @inbounds for k in eachindex(tz)
                d = hypot(tE[k] - x[i], tN[k] - y[j])
                dmin = min(dmin, d)
                d <= rmax || continue
                w = exp(-d^2 / (2σ^2)); n += 1; ws += w; vs += w * tz[k]
            end
            (n >= nmin && dmin <= rnear) && (out[i, j] = vs / ws)
        end
    end
    return out
end

"""
    lgm_maps(r = valais_region(); dx = 0.25, kelly = (;)) -> NamedTuple

The LGM ice on the grid of [`fetch_topography`](@ref)`(r; dx)`: `x`, `y`, `topo` (km), the ice surface of Bini et al.
(2009) `bini` and of the Kelly et al. (2004) trimlines `kelly` (km a.s.l.; NaN where not defined), the ice thickness
above the present topography `thick_bini`, `thick_kelly` (km; 0 where the topography stands above the ice surface,
NaN where the surface is not defined), and the trimlines `trimlines` ([`read_trimlines_kelly2004`](@ref)). `kelly` is
passed on to [`lgm_surface_kelly`](@ref).

The present topography includes the glaciers and the Quaternary fill: for the thickness above the bedrock, subtract
from the bedrock elevation instead (e.g. [`fetch_swissbedrock`](@ref)).
"""
function lgm_maps(r::ValaisRegion = valais_region(); dx = 0.25, kelly = (;))
    x, y, topo = fetch_topography(r; dx)
    bini = lgm_bini_on_grid(x, y)
    tl = read_trimlines_kelly2004()
    ks = lgm_surface_kelly(x, y; trimlines = tl, kelly...)
    thick(s) = [isnan(s[I]) || isnan(topo[I]) ? NaN : max(s[I] - topo[I], 0.0) for I in CartesianIndices(s)]
    return (; x, y, topo, bini, kelly = ks, thick_bini = thick(bini), thick_kelly = thick(ks), trimlines = tl)
end

"""
    write_lgm_paraview(m, outdir = datadir("output"); lift = 0.01)

Write the LGM ice of [`lgm_maps`](@ref) for ParaView:
- `valais_lgm.vts`: the topographic surface (raised by `lift` km to draw over `valais_surface.vts`) with fields
  `IceSurface_Bini_km`, `IceSurface_Kelly_km`, `IceThickness_Bini_km`, `IceThickness_Kelly_km` (NaN where not defined);
- `valais_lgm_ice.vts`: the LGM ice surface itself, from the trimlines where they are defined and from Bini elsewhere
  (field `Source`: 1 Kelly, 2 Bini; cells with no LGM ice are at the topography, with `Source` NaN);
- `valais_trimlines.vtu`: the trimlines, as points at their elevation, with fields `Id` and `Elevation_km`.
"""
function write_lgm_paraview(m, outdir = datadir("output"); lift = 0.01)
    mkpath(outdir)
    topo = replace(m.topo, NaN => 0.0)
    X, Y, Z = xyz_grid(m.x, m.y, 0.0)
    f(a) = reshape(a, size(X))
    Z[:, :, 1] .= topo .+ lift
    write_paraview(CartData(X, Y, copy(Z), (IceSurface_Bini_km = f(m.bini), IceSurface_Kelly_km = f(m.kelly),
                                            IceThickness_Bini_km = f(m.thick_bini), IceThickness_Kelly_km = f(m.thick_kelly))),
                   joinpath(outdir, "valais_lgm"))
    src = [isfinite(m.kelly[I]) ? 1.0 : isfinite(m.bini[I]) ? 2.0 : NaN for I in CartesianIndices(topo)]
    Z[:, :, 1] .= [s == 1 ? max(m.kelly[I], topo[I]) : s == 2 ? max(m.bini[I], topo[I]) : topo[I]
                   for (I, s) in zip(CartesianIndices(topo), src)]
    write_paraview(CartData(X, Y, Z, (Source = f(src),)), joinpath(outdir, "valais_lgm_ice"))
    t = m.trimlines
    write_paraview(CartData(t.E, t.N, t.z, (Id = Float64.(t.id), Elevation_km = t.z)), joinpath(outdir, "valais_trimlines");
                   PointsData = true)
    return nothing
end
