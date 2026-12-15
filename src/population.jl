# Population: the federal censuses 1850–2000 per commune, the population per hectare (STATPOP, since 2010), the commune
# boundaries of any date since 1850 and the buildings of the federal register (GWR) with their construction period.
# All from the Federal Statistical Office (BFS/OFS), free use with the source given.

# Eidgenössische Volkszählung: "Bevölkerungsentwicklung nach institutionellen Gliederungen, 1850-2000" (PX file,
# px-x-4004000000_101): resident population per commune in its extent of 2000
const CENSUS_1850_2000_URL = "https://dam-api.bfs.admin.ch/hub/api/dam/assets/241082/master"
const STATPOP_URL(year) = "https://data.geo.admin.ch/ch.bfs.statistik-bevoelkerung_haushalte/statistik-bevoelkerung_haushalte_$(year)/statistik-bevoelkerung_haushalte_$(year)_ha_2056.csv"
const COMMUNES_URL(date, level) = "https://data.geo.admin.ch/ch.bfs.historisierte-administrative_grenzen_$(level)/historisierte-administrative_grenzen_$(level)_$(date)/historisierte-administrative_grenzen_$(level)_$(date)_gemeinde_2056.geojson"
const GWR_URL(canton) = "https://public.madd.bfs.admin.ch/$(lowercase(canton)).zip"
# GWR construction periods (GBAUP): code => (first, last) year
const GWR_PERIODS = Dict(8011 => (0, 1918), 8012 => (1919, 1945), 8013 => (1946, 1960), 8014 => (1961, 1970),
    8015 => (1971, 1980), 8016 => (1981, 1985), 8017 => (1986, 1990), 8018 => (1991, 1995), 8019 => (1996, 2000),
    8020 => (2001, 2005), 8021 => (2006, 2010), 8022 => (2011, 2015), 8023 => (2016, 9999))

"""
    fetch_census_population(; canton = "Valais", cache = true) -> (; bfs, name, year, date, pop)

Resident population of the communes of a canton at the federal censuses 1850–2000 (BFS, Eidgenössische Volkszählung,
table `px-x-4004000000_101`). The communes are those of the census of 2000 (`bfs` their BFS number, `name`), with the
earlier counts brought to their extent of 2000; their boundaries are those of 1 January 2001 ([`commune_boundaries`](@ref)).
`pop[k, t]` is the population of commune `k` in `year[t]` (1850, 1860, …, 1930, 1941, 1950, …, 2000; NaN where
missing) and `date[t]` the census day as a decimal year (e.g. 1 December 1941 = 1941.92). `canton` is (part of) the
name of the canton as the table gives it, in its own language (e.g. "Valais", "Bern", "Ticino").
The table is downloaded once to `data/raw/census_1850-2000.px`.
"""
function fetch_census_population(; canton = "Valais", cache = true)
    mkpath(datadir("raw"))
    file = datadir("raw", "census_1850-2000.px")
    if !(cache && isfile(file))
        @info "Downloading the federal censuses 1850-2000 per commune (BFS) ..."
        Downloads.download(CENSUS_1850_2000_URL, file)
    end
    return _parse_census_px(String(map(Char, read(file))), canton)     # the PX file is Latin-1
end

# PX table: stub "- canton" / ">> district" / "......<BFS number> <commune>", heading the census years
function _parse_census_px(txt::AbstractString, canton)
    stub = [m[1] for m in eachmatch(r"\"([^\"]*)\"", match(r"VALUES\(\"Kanton[^=]*=(.*?);"s, txt)[1])]
    year = [parse(Int, m[1]) for m in eachmatch(r"\"(\d{4})\"", match(r"VALUES\(\"Jahr\"\)=(.*?);"s, txt)[1])]
    data = [something(tryparse(Float64, t), NaN) for t in split(match(r"\nDATA=(.*?);"s, txt)[1])]
    length(data) == length(stub) * length(year) || error("fetch_census_population: unexpected size of the table")
    D = permutedims(reshape(data, length(year), length(stub)))
    k0 = findfirst(s -> startswith(s, "- ") && occursin(canton, s), stub)
    isnothing(k0) && error("fetch_census_population: no canton \"$(canton)\" (use its name in its own language, e.g. \"Valais\")")
    k1 = something(findnext(s -> startswith(s, "- "), stub, k0 + 1), length(stub) + 1) - 1
    rows = [k for k in k0+1:k1 if startswith(stub[k], "......")]
    bfs = [parse(Int, stub[k][7:10]) for k in rows]
    name = [String(strip(stub[k][11:end])) for k in rows]
    # census days: 1 December from 1870 on (1850: 18 March, 1860: 10 December)
    date = [y == 1850 ? 1850.21 : y == 1860 ? 1860.94 : y + 0.92 for y in year]
    return (; bfs, name, year, date, pop = D[rows, :])
end

"""
    commune_boundaries(date = "2001-01-01"; level = "g1") -> path of a GeoJSON file

The boundaries of the Swiss communes on `date` (BFS, generalised boundaries since 1850, `ch.bfs.historisierte-
administrative_grenzen_<level>`, LV95), downloaded once to `data/raw/`. The features carry the BFS number `GDENR`, the
name `GDENAME`, the canton `KTKZ` and the area `AREA_HA`. Use [`communes_on_grid`](@ref) to rasterise them.
"""
function commune_boundaries(date::AbstractString = "2001-01-01"; level = "g1")
    mkpath(datadir("raw"))
    file = datadir("raw", "communes_$(level)_$(date).geojson")
    if !isfile(file)
        @info "Downloading the commune boundaries of $(date) (BFS) ..."
        Downloads.download(COMMUNES_URL(date, level), file * ".part"); mv(file * ".part", file; force = true)
    end
    return file
end

"""
    communes_on_grid(x, y; date = "2001-01-01", level = "g1") -> Matrix{Int}

The BFS number of the commune containing each cell centre of the LV95 grid `x`, `y` (km) on `date` (0 outside
Switzerland and in the lakes that belong to no commune).
"""
communes_on_grid(x, y; date = "2001-01-01", level = "g1") =
    _rasterize(commune_boundaries(date; level), nothing, x, y, ["-a", "GDENR"])

"""
    fetch_statpop(year = 2025, r = valais_region(); cache = true) -> (; E, N, pop)

The permanent resident population per hectare of the population statistics STATPOP (BFS, `BBTOT`, since 2010) in the
region `r`: `E`, `N` are the LV95 coordinates (km) of the centres of the inhabited 100 m cells, `pop` their population.
For data protection the BFS gives cells of 1 to 3 inhabitants as 3. The Swiss table (~70 MB) is downloaded once to
`data/raw/statpop_<year>_ha.csv`.
"""
function fetch_statpop(year::Integer = 2025, r::ValaisRegion = valais_region(); cache = true)
    mkpath(datadir("raw"))
    file = datadir("raw", "statpop_$(year)_ha.csv")
    if !(cache && isfile(file))
        @info "Downloading STATPOP $(year) per hectare (BFS, ~70 MB) ..."
        Downloads.download(STATPOP_URL(year), file * ".part"); mv(file * ".part", file; force = true)
    end
    E = Float64[]; N = Float64[]; pop = Float64[]
    open(file) do io
        h = split(readline(io), ';')
        ie, in_, ip = findfirst(==("E_KOORD"), h), findfirst(==("N_KOORD"), h), findfirst(==("BBTOT"), h)
        for l in eachline(io)
            c = split(l, ';'; limit = ip + 1)
            e, n = (parse(Float64, c[ie]) + 50) / 1e3, (parse(Float64, c[in_]) + 50) / 1e3
            (r.E[1] <= e <= r.E[2] && r.N[1] <= n <= r.N[2]) || continue
            push!(E, e); push!(N, n); push!(pop, parse(Float64, c[ip]))
        end
    end
    return (; E, N, pop)
end

"""
    fetch_buildings(canton = "VS", r = valais_region(); force = false)
        -> (; egid, E, N, built, first, last, status, category, dwellings, commune)

The buildings of the federal register of buildings and dwellings (GWR, BFS, public level A) of a canton, in the region
`r`. `E`, `N` are LV95 km; `built` is the year of construction (`GBAUJ`, 0 if unknown) and `first`, `last` the years of
its construction period (`GBAUP`, e.g. 1919–1945; 0, 0 if unknown; `first` = 0 for "before 1919"). `status` is
`GSTAT` (1004 = existing), `category` `GKAT` (1020–1040 = with dwellings, 1060 = without, 1080 = special),
`dwellings` the number of dwellings today and `commune` the BFS number of today's commune. The register holds today's
buildings: those demolished are missing. The cantonal export (~60 MB) is downloaded once to `data/raw/gwr/`.
"""
function fetch_buildings(canton::AbstractString = "VS", r::ValaisRegion = valais_region(); force = false)
    dir = datadir("raw", "gwr"); mkpath(dir)
    zip = joinpath(dir, "$(lowercase(canton)).zip")
    csv = joinpath(dir, "gebaeude_batiment_edificio_$(lowercase(canton)).csv")
    if force || !isfile(csv)
        if force || !isfile(zip)
            @info "Downloading the building register (GWR) of $(uppercase(canton)) (BFS) ..."
            Downloads.download(GWR_URL(canton), zip * ".part"); mv(zip * ".part", zip; force = true)
        end
        tmp = mktempdir(dir)
        run(`unzip -o -q $zip gebaeude_batiment_edificio.csv -d $tmp`)
        mv(joinpath(tmp, "gebaeude_batiment_edificio.csv"), csv; force = true); rm(tmp; recursive = true)
    end
    egid = Int[]; E = Float64[]; N = Float64[]; built = Int[]; first = Int[]; last = Int[]; status = Int[]
    category = Int[]; dwellings = Int[]; commune = Int[]
    toint(s) = something(tryparse(Int, s), 0)
    open(csv) do io
        h = split(readline(io), '\t')
        col(k) = findfirst(==(k), h)
        ie, in_, ib, ip, is, ik, iw, ig, id = col("GKODE"), col("GKODN"), col("GBAUJ"), col("GBAUP"), col("GSTAT"),
                                              col("GKAT"), col("GANZWHG"), col("GGDENR"), col("EGID")
        for l in eachline(io)
            c = split(l, '\t')
            e, n = tryparse(Float64, c[ie]), tryparse(Float64, c[in_])
            (e === nothing || n === nothing) && continue
            e, n = e / 1e3, n / 1e3
            (r.E[1] <= e <= r.E[2] && r.N[1] <= n <= r.N[2]) || continue
            p = get(GWR_PERIODS, toint(c[ip]), (0, 0))
            push!(egid, toint(c[id])); push!(E, e); push!(N, n); push!(built, toint(c[ib])); push!(first, p[1])
            push!(last, p[2]); push!(status, toint(c[is])); push!(category, toint(c[ik])); push!(dwellings, toint(c[iw]))
            push!(commune, toint(c[ig]))
        end
    end
    return (; egid, E, N, built, first, last, status, category, dwellings, commune)
end
