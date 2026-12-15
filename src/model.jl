"""
Phase numbering of the 3D model.
"""
const PHASES = (
    air = 0,
    quaternary = 1,              # unconsolidated deposits (swissBEDROCK TMUD)
    consolidated_sediments = 2,  # Alpine sedimentary cover/nappes (3D-ALPS; Morcles sedimentary units)
    upper_crust = 3,
    lower_crust = 4,
    mantle = 5,                  # below the European Moho (Spada et al. 2013)
    adriatic_mantle = 6,         # Adriatic mantle wedge (Ivrea body): below Adriatic Moho, above European Moho
    ice = 7,                     # glaciers (Swiss Glacier Thickness R2020; `glaciers = true`)
    water = 8,                   # lakes (swissBATHY3D; `lakes = true`)
    synthetic_quaternary = 9,    # SYNTHETIC Quaternary fill where swissBEDROCK has no data (Rhône valley east of Visp;
                                 # see synthetic_quaternary_fill; `synthetic_fill = true`): not data, a valley-shaped guess
)
const PHASE_NAMES = Dict(v => k for (k, v) in pairs(PHASES))

"""
    model_interfaces(x, y, topo, tmud) -> NamedTuple of matrices (km / kg m⁻³)

Layer interfaces on the LV95 grid `x`, `y` from the combined data sets:
- `topo`    : surface (swissALTIRegio): the surface of the glaciers and lakes
- `ice`, `water` : ice thickness and water depth (km; keywords, default 0, see [`ice_water_thickness`](@ref))
- `solid`   : solid surface = topo - ice - water (the glacier bed, the lake floor, or the topography)
- `bed`     : bedrock = solid - Quaternary thickness (swissBEDROCK counts it from the glacier bed and the lake floor;
              0 thickness outside CH), with the synthetic fill where it is given
- `quat_thickness` : the Quaternary thickness, data and synthetic; `quat_synthetic` : `true` in the columns whose fill is
              synthetic ([`synthetic_quaternary_fill`](@ref), keyword `synthetic`, km; where it is thicker than the
              swissBEDROCK fill of the cell). Their fill is the phase `PHASES.synthetic_quaternary` (9).
- `base_cs` : base of consolidated sediments = min(bedrock, 3D-ALPS top of upper crust)
- `moho_eu`, `moho_ad` : European / Adriatic Moho (Spada et al. 2013)
- `wedge_base` : base of the Adriatic mantle wedge (Ivrea body), where `moho_ad` exists: the European Moho, except within
             `wedge_taper` km (default 20) of the western edge of the Spada et al. Adriatic Moho, where it rises linearly to
             the Adriatic Moho, so that the wedge thins to a tip with European crust below it (see [`wedge_base`](@ref))
- `conrad`  : upper/lower crust boundary, placed at the 3D-ALPS fraction of the crystalline crust
             thickness between `base_cs` and the Spada Moho
- `rho_*`   : 3D-ALPS densities of consolidated sediments, upper/lower crust, mantle
"""
function model_interfaces(x, y, topo, tmud; ice = nothing, water = nothing, wedge_taper = 20.0, synthetic = nothing)
    Ee, Ne, Ze = read_moho_spada(1)
    Ea, Na, Za = read_moho_spada(2)
    moho_eu = interpolate_scattered(Ee, Ne, Ze, x, y; radius = 7.5)
    moho_ad = interpolate_scattered(Ea, Na, Za, x, y; radius = 7.5, maxdist = 5.0)
    wbase = wedge_base(x, y, moho_eu, moho_ad, (Ea, Na); taper = wedge_taper)
    a = alps3d_on_grid(x, y)
    t = replace(topo, NaN => 0.0)
    q = clamp.(replace(tmud, NaN => 0.0), 0.0, Inf)
    s = synthetic === nothing ? zeros(size(q)) : clamp.(replace(Float64.(synthetic), NaN => 0.0), 0.0, Inf)
    quat_synthetic = s .> q
    q = q .+ s
    h = ice === nothing ? zeros(size(t)) : Float64.(ice)
    w = water === nothing ? zeros(size(t)) : Float64.(water)
    solid = t .- h .- w
    bed = solid .- q
    base_cs = max.(min.(bed, a.top_uc), moho_eu .+ 2.0)
    f = clamp.((a.top_uc .- a.top_lc) ./ (a.top_uc .- a.top_lm), 0.05, 0.95)
    conrad = base_cs .- f .* (base_cs .- moho_eu)
    return (; topo = t, ice = h, water = w, solid, bed, quat_thickness = q, quat_synthetic, base_cs, conrad, moho_eu, moho_ad,
            wedge_base = wbase, rho_cs = a.rho_cs, rho_uc = a.rho_uc, rho_lc = a.rho_lc, rho_lm = a.rho_lm)
end

"""
    wedge_base(x, y, moho_eu, moho_ad, (Ea, Na); taper = 20.0, dx_edge = 1.0) -> Matrix

Base of the Adriatic mantle wedge (Ivrea body) on the grid `x`, `y` (km), where the Adriatic Moho `moho_ad` exists
(`NaN` elsewhere). The Adriatic Moho of Spada et al. (2013) ends at its western edge at about 19 km depth, above a
European Moho at about 53 km: filling the whole column between them with Adriatic mantle would end the wedge in a
vertical wall. Here the base of the wedge is the European Moho at more than `taper` km from that edge, and rises linearly
to the Adriatic Moho at the edge: the wedge thins to a tip, with European crust below it. `taper = 0` gives the wedge down
to the European Moho everywhere.

The distance to the edge is measured on a fixed grid (spacing `dx_edge` km) over the whole Spada et al. Adriatic Moho
(points `Ea`, `Na`), not on `x`, `y`: the wedge is the same on every grid and every part of a grid.
"""
function wedge_base(x, y, moho_eu, moho_ad, (Ea, Na); taper = 20.0, dx_edge = 1.0)
    wb = fill(NaN, size(moho_ad))
    taper <= 0 && return ifelse.(isnan.(moho_ad), NaN, moho_eu)
    d = _distance_to_edge(Ea, Na, x, y; dx = dx_edge)
    for c in eachindex(wb)
        isnan(moho_ad[c]) && continue
        w = clamp(d[c] / taper, 0.0, 1.0)
        wb[c] = moho_ad[c] - w * (moho_ad[c] - moho_eu[c])
    end
    return wb
end

# distance (km) from the columns x, y to the edge of the area covered by the points (Ea, Na) (the area where
# interpolate_scattered with maxdist = 5 km gives values), measured on a fixed grid of spacing dx over all the points
const _EDGE_CACHE = Dict{UInt, Any}()
function _distance_to_edge(Ea, Na, x, y; dx = 1.0)
    key = hash((Ea, Na, dx))
    gx, gy, D = get!(_EDGE_CACHE, key) do
        e0 = floor(minimum(Ea) / dx) * dx - 10; e1 = ceil(maximum(Ea) / dx) * dx + 10
        n0 = floor(minimum(Na) / dx) * dx - 10; n1 = ceil(maximum(Na) / dx) * dx + 10
        gx = collect(e0:dx:e1); gy = collect(n0:dx:n1)
        cov = .!isnan.(interpolate_scattered(Ea, Na, ones(length(Ea)), gx, gy; radius = 0.0, maxdist = 5.0))
        # edge cells: uncovered cells next to a covered one
        ex = Float64[]; ey = Float64[]
        for j in axes(cov, 2), i in axes(cov, 1)
            cov[i, j] && continue
            any(cov[clamp(i + a, 1, end), clamp(j + b, 1, end)] for a in -1:1, b in -1:1) || continue
            push!(ex, gx[i]); push!(ey, gy[j])
        end
        D = fill(0.0, size(cov))
        Threads.@threads for j in axes(cov, 2)
            for i in axes(cov, 1)
                cov[i, j] || continue
                D[i, j] = minimum(hypot(gx[i] - ex[k], gy[j] - ey[k]) for k in eachindex(ex))
            end
        end
        (gx, gy, D)
    end
    # bilinear interpolation onto the columns
    out = zeros(length(x), length(y))
    for j in eachindex(y), i in eachindex(x)
        fi = clamp((x[i] - gx[1]) / (gx[2] - gx[1]) + 1, 1, length(gx)); fj = clamp((y[j] - gy[1]) / (gy[2] - gy[1]) + 1, 1, length(gy))
        i0 = min(floor(Int, fi), length(gx) - 1); j0 = min(floor(Int, fj), length(gy) - 1); a = fi - i0; b = fj - j0
        out[i, j] = (1 - a) * (1 - b) * D[i0, j0] + a * (1 - b) * D[i0 + 1, j0] + (1 - a) * b * D[i0, j0 + 1] + a * b * D[i0 + 1, j0 + 1]
    end
    return out
end

"""
    top_cell_height(z, t) -> Float64

Height of the top solid cell of a column with surface elevation `t` on the vertical levels `z` (increasing): the cell
of the highest level `z[k] ≤ t`, from the midpoint to the level below to the midpoint to the level above.
"""
function top_cell_height(z, t)
    n = length(z)
    k = clamp(searchsortedlast(z, t), 1, n)
    lo = k > 1 ? (z[k] - z[k-1]) / 2 : 0.0
    hi = k < n ? (z[k+1] - z[k]) / 2 : 0.0
    return k == 1 ? 2hi : k == n ? 2lo : lo + hi
end

"""
    drop_thin_deposits(topo, tmud, z, fraction) -> tmud

The Quaternary thickness `tmud` with the deposits dropped (thickness 0, the bedrock reaches the surface) in the columns
where they fill less than `fraction` of the top solid cell ([`top_cell_height`](@ref) on the levels `z`). A cell takes
the material at its level, so a deposit of a few metres would otherwise make a whole top cell of Quaternary when it
reaches below that level, and none when it does not. `NaN` (no data) stays `NaN`; `topo` is in km like `tmud` and `z`.
"""
function drop_thin_deposits(topo, tmud, z, fraction)
    out = copy(tmud)
    for c in eachindex(topo, tmud)
        q = tmud[c]
        (isnan(q) || q <= 0) && continue
        t = isnan(topo[c]) ? 0.0 : topo[c]
        q < fraction * top_cell_height(z, t) && (out[c] = zero(q))
    end
    return out
end

"""
    valais_model_maps(r = valais_region(); dx = 0.25, z = nothing, fine_band = :auto, dz_fine = 0.025,
                      dz_max_up = 0.25, dz_max_down = 2.0, growth = 1.08, morcles = true, min_fill = 0.0,
                      glaciers = false, lakes = false, synthetic_fill = true) -> NamedTuple

The 3D model as maps: the grid axes `x`, `y` (LV95, km; uniform spacing `dx`) and `z` (vertical levels, see
[`refined_levels`](@ref); `fine_band = :auto` derives the refined band from swissBEDROCK, or pass a tuple
`(zlow, zhigh)`; pass `z` to give the levels explicitly), the layer `interfaces` on `x`, `y`
([`model_interfaces`](@ref)) and the Morcles voxel model (`morcles`, or `nothing`).

`min_fill`: Quaternary deposits that fill less than this fraction of the column's top cell are dropped
([`drop_thin_deposits`](@ref)); e.g. `min_fill = 0.5` makes a top cell Quaternary only if the deposit fills at least
half of it. The default `0` keeps all deposits.

`glaciers = true`, `lakes = true`: the glaciers (ice, `PHASES.ice`) and lakes (water, `PHASES.water`) between the
topography and the solid surface, see [`ice_water_thickness`](@ref). Without them the model fills the glaciers with rock
and the lakes with Quaternary deposits.

`synthetic_fill = true`: where swissBEDROCK has no data in the Rhône valley east of Visp, a synthetic, valley-shaped
Quaternary fill ([`synthetic_quaternary_fill`](@ref)) in its own phase, `PHASES.synthetic_quaternary` (9), with the
velocity law `synthetic_quaternary` (by default that of the Quaternary). `false`: no fill there, as in swissBEDROCK.

This is all that is needed to fill any part of the 3D grid with [`valais_model_block`](@ref); it is small (2D), so every
process of a parallel run can hold it.
"""
function valais_model_maps(r::ValaisRegion = valais_region(); dx = 0.25, z = nothing, fine_band = :auto, dz_fine = 0.025,
                           dz_max_up = 0.25, dz_max_down = 2.0, growth = 1.08, morcles = true, min_fill = 0.0,
                           glaciers = false, lakes = false, synthetic_fill = true)
    x, y, topo = fetch_topography(r; dx = dx)
    _, _, _, tmud = fetch_swissbedrock(r; dx = dx)
    syn = synthetic_fill ? synthetic_quaternary_fill(x, y) : nothing
    if z === nothing
        band = fine_band === :auto ? fine_band_from_bedrock(topo, syn === nothing ? tmud : replace(tmud, NaN => 0.0) .+ syn) : fine_band
        z = refined_levels(r.z[1], r.z[2]; fine = band, dz_fine, dz_max_up, dz_max_down, growth)
        @info "Vertical grid: $(length(z)) levels, dz = $(dz_fine) km in [$(round(band[1], digits=3)), $(round(band[2], digits=3))] km"
    end
    if min_fill > 0
        thin = drop_thin_deposits(topo, tmud, z, min_fill)
        @info "Quaternary deposits filling less than $(min_fill) of the top cell dropped in $(count(.!isequal.(thin, tmud))) of $(count(>(0), replace(tmud, NaN => 0.0))) columns with deposits"
        tmud = thin
        syn === nothing || (syn = drop_thin_deposits(topo, syn, z, min_fill))
    end
    B = ice_water_thickness(r, topo; dx, glaciers, lakes)
    interfaces = model_interfaces(x, y, topo, tmud; B..., synthetic = syn)
    return (; x, y, z, interfaces, morcles = morcles ? read_morcles() : nothing)
end

# ---------------------------------------------------------------------------------------------------------------------
# The units of a column and their boundaries
# ---------------------------------------------------------------------------------------------------------------------

# the interfaces that can bound a unit, and those that are meshed as grid levels of the curvilinear mesh (a node on them
# follows `interface_above`); a node on the topography, the solid surface or the bedrock always takes the unit below
const _BOUNDARIES = (:topo, :solid, :bed, :base_cs, :conrad, :moho_eu, :moho_ad, :wedge_base)
"""
The interfaces of [`model_interfaces`](@ref) that can be grid levels of a curvilinear mesh: a node exactly on one of
them follows `interface_above` (see [`column_units`](@ref)).
"""
const MESHED_INTERFACES = (:base_cs, :conrad, :moho_eu, :moho_ad)

# the material rules, strictly inside the units (away from any interface): the only definition of which unit lies where
function _phase_inside(I, i, j, z)
    z > I.topo[i, j] && return PHASES.air
    if haskey(I, :solid) && z > I.solid[i, j]
        return I.water[i, j] > 0 ? PHASES.water : PHASES.ice
    end
    if z > I.bed[i, j]
        return haskey(I, :quat_synthetic) && I.quat_synthetic[i, j] ? PHASES.synthetic_quaternary : PHASES.quaternary
    end
    z > I.base_cs[i, j] && return PHASES.consolidated_sediments
    mad, meu = I.moho_ad[i, j], I.moho_eu[i, j]
    wb = haskey(I, :wedge_base) ? I.wedge_base[i, j] : meu             # (interfaces without it: the wedge reaches the Moho)
    !isnan(mad) && wb < z < mad && return PHASES.adriatic_mantle      # Adriatic wedge (Ivrea), below the sediments
    z > I.conrad[i, j] && return PHASES.upper_crust
    z > meu && return PHASES.lower_crust
    return PHASES.mantle
end

"""
    column_units(interfaces, i, j) -> Vector{NamedTuple{(:phase, :top, :bottom)}}

The units of the column `i`, `j` of the interfaces of [`model_interfaces`](@ref), from the top (air, `top = Inf`) to the
bottom (`bottom = -Inf`): the phase of each and the heights (km) of its top and bottom. Units of zero thickness are left
out, so two consecutive units always differ and each boundary between them is a contact of the model, e.g. the European
Moho is a contact of lower crust over mantle, or of Adriatic mantle over mantle under the Adriatic wedge. See
[`interface_contacts`](@ref) for the units on both sides of an interface over a whole map.

The units and their contacts are explicit, as in the Structural Topology Model of Monti et al. (2026,
doi:10.5194/egusphere-2026-5626): a column is a simple case of its graph of units and boundaries.

[`valais_model_block`](@ref) takes the phase of a node from this stack: a node exactly on a boundary takes the unit
below it, or with `interface_above` the unit above it if the boundary is one of the meshed interfaces
(`MESHED_INTERFACES`) and that unit is not air. The Morcles model then replaces the units below the bedrock surface in
its box.
"""
function column_units(I, i, j)
    zs = Float64[]
    for s in _BOUNDARIES
        haskey(I, s) || continue
        v = Float64(I[s][i, j])
        isnan(v) || push!(zs, v)
    end
    sort!(unique!(zs); rev = true)
    units = NamedTuple{(:phase, :top, :bottom), Tuple{Int8, Float64, Float64}}[]
    for n in 0:length(zs)
        top = n == 0 ? Inf : zs[n]
        bot = n == length(zs) ? -Inf : zs[n + 1]
        ph = Int8(_phase_inside(I, i, j, n == 0 ? bot + 1 : n == length(zs) ? top - 1 : (top + bot) / 2))
        if !isempty(units) && units[end].phase == ph
            units[end] = (phase = ph, top = units[end].top, bottom = bot)    # not a contact: same unit on both sides
        else
            push!(units, (phase = ph, top, bottom = bot))
        end
    end
    return units
end

# the unit below the height z (the unit that contains z, or the one below a boundary at z) and the unit above it
_unit_below(col, z) = col[findfirst(u -> z > u.bottom, col)].phase
_unit_above(col, z) = col[findlast(u -> z < u.top, col)].phase

# whether the height z is exactly on a meshed interface of the column
_on_meshed(I, i, j, z) = z == I.base_cs[i, j] || z == I.conrad[i, j] || z == I.moho_eu[i, j] || z == I.moho_ad[i, j]

"""
    interface_contacts(interfaces, name) -> (; below, above)

The phases on both sides of the interface `name` (e.g. `:moho_eu`, `:conrad`, `:base_cs`) of [`model_interfaces`](@ref) in
every column: matrices of the phase just below and just above it ([`column_units`](@ref)). Where both are the same, the
interface is not a contact of the model there (e.g. the Adriatic Moho inside the consolidated sediments). Where the
interface is `NaN`, both are -1.
"""
function interface_contacts(I, name::Symbol)
    S = I[name]
    below = fill(Int8(-1), size(S)); above = fill(Int8(-1), size(S))
    Threads.@threads for j in axes(S, 2)
        for i in axes(S, 1)
            isnan(S[i, j]) && continue
            col = column_units(I, i, j)
            below[i, j] = _unit_below(col, S[i, j]); above[i, j] = _unit_above(col, S[i, j])
        end
    end
    return (; below, above)
end

# velocity law of a phase: from `V`, or the default for ice and water when `V` (user laws) has none
_law(V, name) = haskey(V, name) ? V[name] : DEFAULT_VELOCITIES[name]

# velocity law and 3D-ALPS density of a solid phase below the solid surface
function _phase_law(V, I, i, j, ph)
    ph == PHASES.quaternary             && return V.quaternary, NaN
    ph == PHASES.synthetic_quaternary   && return (haskey(V, :synthetic_quaternary) ? V.synthetic_quaternary : V.quaternary), NaN
    ph == PHASES.consolidated_sediments && return V.consolidated_sediments, I.rho_cs[i, j]
    ph == PHASES.upper_crust            && return V.upper_crust, I.rho_uc[i, j]
    ph == PHASES.lower_crust            && return V.lower_crust, I.rho_lc[i, j]
    ph == PHASES.adriatic_mantle        && return V.adriatic_mantle, I.rho_lm[i, j]
    return V.mantle, I.rho_lm[i, j]
end

"""
    _model_point(maps, i, j, zk, V = DEFAULT_VELOCITIES, col = column_units(maps.interfaces, i, j))
        -> (phase, Vp, Vs, Rho, MorclesUnit)

Material of the model at the height `zk` (km) in the column `maps.x[i]`, `maps.y[j]` of [`valais_model_maps`](@ref) (or
[`valais_curvilinear_maps`](@ref)): the rules of [`build_valais_model`](@ref), shared by the rectilinear and the
curvilinear grids. The phase comes from the units of the column (`col`, [`column_units`](@ref)). Above the topography,
the phase is `PHASES.air` and the other values are 0. Between the topography and the solid surface
(`interfaces.solid`), the phase is `PHASES.water` (lakes) or `PHASES.ice` (glaciers). The velocity laws of the solid
phases take the depth below the solid surface.
"""
function _model_point(maps, i, j, zk, V = DEFAULT_VELOCITIES, col = column_units(maps.interfaces, i, j))
    I, mm = maps.interfaces, maps.morcles
    ph = _unit_below(col, zk)
    # with `interface_above` (curvilinear meshes for SeismicWavePC), a node on a meshed interface takes the unit above
    if get(maps, :interface_above, false) && _on_meshed(I, i, j, zk)
        a = _unit_above(col, zk)
        a == PHASES.air || (ph = a)
    end
    ph == PHASES.air && return (Int8(PHASES.air), 0f0, 0f0, 0f0, Int8(0))
    t = I.topo[i, j]
    if ph == PHASES.water || ph == PHASES.ice   # lake water or glacier ice
        law = _law(V, ph == PHASES.water ? :water : :ice)
        vp, vs = velocity(law, t - zk)
        return (Int8(ph), Float32(vp), Float32(vs), Float32(law.rho), Int8(0))
    end
    d = (haskey(I, :solid) ? I.solid[i, j] : t) - zk     # depth below the solid surface
    # the Morcles model replaces the units below the bedrock surface in its box (a lower-order unit of the sediments and
    # the upper crust)
    mu = Int8(0)
    if mm !== nothing && ph != PHASES.quaternary && ph != PHASES.synthetic_quaternary
        mu = morcles_unit_at(mm, maps.x[i], maps.y[j], zk)
        mu > 0 && (ph = mu == 1 ? PHASES.upper_crust : PHASES.consolidated_sediments)
    end
    law, rho = _phase_law(V, I, i, j, ph)
    vp, vs = velocity(law, d)
    return (Int8(ph), Float32(vp), Float32(vs), Float32(isnan(law.rho) ? rho : law.rho), mu)
end

# ---------------------------------------------------------------------------------------------------------------------
# Check of the order of the phases in the columns of a model
# ---------------------------------------------------------------------------------------------------------------------

# rank of each phase from the bottom of a column to the top (index: phase + 1); upward, the rank never decreases. The
# Adriatic mantle wedge is not in this order (rank 0): it lies over mantle or crust, below the consolidated sediments
const _PHASE_RANK = let r = zeros(Int, length(PHASES))
    for (p, k) in ((:mantle, 1), (:lower_crust, 2), (:upper_crust, 3), (:consolidated_sediments, 4), (:quaternary, 5),
                   (:synthetic_quaternary, 5),
                   (:ice, 6), (:water, 6), (:air, 7))
        r[PHASES[p] + 1] = k
    end
    Tuple(r)
end

"""
    check_phase_order(Phases; MorclesUnit = nothing, maxreport = 20) -> (; nbad, columns, examples)

Check the order of the phases in every column of a model (`Phases` of [`valais_model_block`](@ref), on a rectilinear
grid or a curvilinear mesh; the third index goes upward). From the bottom to the top of a column, the phases follow

    mantle → lower crust → upper crust → consolidated sediments → Quaternary (data or synthetic) → ice or water → air

and any of them may be missing. A node is a violation if it is lower in this order than the node below it, e.g. lower
crust over upper crust. The Adriatic mantle wedge (Ivrea body) is an emplaced body, not a layer of this order: it may lie
over the mantle or the crust, with the crust below it continuing the order of the crust above it, but not above the
consolidated sediments. With `MorclesUnit`, upper crust and consolidated sediments may alternate where either node is in
the Morcles model (its nappes are folded). The order plays the role of the Structural Level of Monti et al. (2026,
doi:10.5194/egusphere-2026-5626), fixed here for the units of the model.

Returns the number of violating pairs of nodes `nbad`, the number of `columns` with at least one, and up to `maxreport`
`examples` `(i, j, k, below, above)`, `k` the lower node of the pair.
"""
function check_phase_order(Phases::AbstractArray{<:Integer, 3}; MorclesUnit = nothing, maxreport = 20)
    nx, ny, nz = size(Phases)
    cs, uc, ad = PHASES.consolidated_sediments, PHASES.upper_crust, PHASES.adriatic_mantle
    ex = NamedTuple{(:i, :j, :k, :below, :above), Tuple{Int, Int, Int, Int8, Int8}}[]
    nbad = 0; columns = 0
    for j in 1:ny, i in 1:nx
        bad_col = false
        kl = 0                                      # the last node below that is not in the Adriatic wedge
        for k in 1:nz
            b = Phases[i, j, k]
            ok = true
            if b == ad
                ok = kl == 0 || _PHASE_RANK[Phases[i, j, kl] + 1] <= _PHASE_RANK[uc + 1]
            elseif kl > 0
                a = Phases[i, j, kl]
                ok = _PHASE_RANK[b + 1] >= _PHASE_RANK[a + 1] ||
                     (MorclesUnit !== nothing && (MorclesUnit[i, j, kl] > 0 || MorclesUnit[i, j, k] > 0) && a in (cs, uc) && b in (cs, uc))
            end
            if !ok
                nbad += 1; bad_col = true
                length(ex) < maxreport && push!(ex, (i = i, j = j, k = k - 1, below = Int8(Phases[i, j, k - 1]), above = Int8(b)))
            end
            b == ad || (kl = k)
        end
        columns += bad_col
    end
    return (; nbad, columns, examples = ex)
end

"""
    valais_model_block(maps, ix = eachindex(maps.x), iy = eachindex(maps.y); velocities = DEFAULT_VELOCITIES,
                       temperature = false, air_value = NaN) -> NamedTuple

Fill the columns `maps.x[ix]`, `maps.y[iy]` (index ranges) of the 3D model of [`valais_model_maps`](@ref) over all
levels `maps.z`: arrays `Phases`, `Vp`, `Vs`, `Rho`, `MorclesUnit` (and `Temperature`) of size
`(length(ix), length(iy), length(maps.z))`, as in [`build_valais_model`](@ref). A block is identical to that part of
the whole model, so a model too large for one process can be built block by block, e.g. one per MPI rank.
"""
function valais_model_block(maps, ix = eachindex(maps.x), iy = eachindex(maps.y); velocities = DEFAULT_VELOCITIES,
                            temperature = false, air_value = NaN)
    # rectilinear levels (vector), the heights of a curvilinear mesh (global array), or none: then the heights of these
    # columns are made here (curvilinear_heights; local indices)
    loc = maps.z === nothing
    z = loc ? curvilinear_heights(maps, ix, iy) : maps.z
    nx, ny, nz = length(ix), length(iy), size(z, ndims(z))
    Phases = zeros(Int8, nx, ny, nz)
    Vp = zeros(Float32, nx, ny, nz); Vs = zeros(Float32, nx, ny, nz); Rho = zeros(Float32, nx, ny, nz)
    Morc = zeros(Int8, nx, ny, nz)
    Threads.@threads for jl in 1:ny
        j = iy[jl]
        for il in 1:nx
            i = ix[il]
            col = column_units(maps.interfaces, i, j)
            for k in 1:nz
                zk = z isa AbstractVector ? z[k] : loc ? z[il, jl, k] : z[i, j, k]
                ph, vp, vs, rho, mu = _model_point(maps, i, j, zk, velocities, col)
                ph == PHASES.air && continue                   # air (set to air_value below)
                Phases[il, jl, k] = ph
                Vp[il, jl, k] = vp; Vs[il, jl, k] = vs; Rho[il, jl, k] = rho
                Morc[il, jl, k] = mu
            end
        end
    end
    air = Phases .== PHASES.air
    for A in (Vp, Vs, Rho)
        A[air] .= Float32(air_value)
    end
    fields = (Phases = Phases, Vp = Vp, Vs = Vs, Rho = Rho, MorclesUnit = Morc)
    if temperature
        T = Float32.(temperature_3dalps(maps.x[ix], maps.y[iy], z isa AbstractVector || loc ? z : z[ix, iy, :]))
        T[air] .= Float32(air_value)
        fields = merge(fields, (Temperature = T,))
    end
    return fields
end

"""
    build_valais_model(r = valais_region(); dx = 0.25, dx_surface = 0.1, z = nothing,
                       fine_band = :auto, dz_fine = 0.025, dz_max_up = 0.25, dz_max_down = 2.0,
                       growth = 1.08, velocities = DEFAULT_VELOCITIES, morcles = true, min_fill = 0.0,
                       temperature = true, air_value = NaN, glaciers = false, lakes = false, synthetic_fill = true,
                       outdir = datadir("output"), write = true)

Build the Valais 3D geological / seismic velocity model on a rectilinear Cartesian LV95 grid (km):
uniform horizontal spacing `dx`, vertical levels refined (`dz_fine`) in the elevation band of the
Quaternary valley fill (see [`refined_levels`](@ref); `fine_band = :auto` derives it from
swissBEDROCK, or pass a tuple `(zlow, zhigh)`; pass `z` to give the levels explicitly).

Data: swissALTIRegio topography, swissBEDROCK Quaternary thickness, swisstopo tectonic map (surface),
3D-ALPS layers & densities, Spada et al. (2013) Moho, 3D-ALPS-TR temperature, Morcles nappe model.

Returns `(; surface, model, z, tecto)`. `model` is a `CartData` with fields `Phases` (see
[`PHASES`](@ref)), `Vp`, `Vs` (km/s), `Rho` (kg/m³), `Temperature` (°C) and `MorclesUnit`
(index into [`MORCLES_UNITS`](@ref), 0 outside). In air cells (`Phases == 0`) Vp, Vs, Rho and
Temperature are set to `air_value` (default `NaN`, which ParaView can render transparent via the
color map's "NaN Opacity"; use e.g. `air_value = 0` for solvers that do not accept NaN).

The 3D model is [`valais_model_maps`](@ref) filled by [`valais_model_block`](@ref) over the whole grid; use these two
to build only a part of it.
"""
function build_valais_model(r::ValaisRegion = valais_region(); dx = 0.25, dx_surface = 0.1, z = nothing,
                            fine_band = :auto, dz_fine = 0.025, dz_max_up = 0.25, dz_max_down = 2.0,
                            growth = 1.08, velocities = DEFAULT_VELOCITIES, morcles = true, min_fill = 0.0,
                            temperature = true, air_value = NaN, glaciers = false, lakes = false, synthetic_fill = true,
                            outdir = datadir("output"), write = true)
    # ---------------- surface (high resolution) ----------------
    xs, ys, topo_s = fetch_topography(r; dx = dx_surface)
    _, _, bem_s, tmud_s = fetch_swissbedrock(r; dx = dx_surface)
    tecto = tectonic_map_on_grid(xs, ys)
    B_s = ice_water_thickness(r, topo_s; dx = dx_surface, glaciers, lakes)
    syn_s = synthetic_fill ? synthetic_quaternary_fill(xs, ys) : zeros(size(topo_s))
    I_s = model_interfaces(xs, ys, topo_s, tmud_s; B_s..., synthetic = syn_s)
    Xs, Ys, Zs = xyz_grid(xs, ys, 0.0)
    Zs[:, :, 1] .= topo_s
    s3(a) = reshape(a, size(a)..., 1)
    surface = CartData(Xs, Ys, Zs, (
        Topography = s3(topo_s), BedrockElevation = s3(bem_s), QuaternaryThickness = s3(tmud_s),
        SyntheticQuaternaryThickness = s3(syn_s),
        TectoLevel1 = s3(tecto.level1), TectoLevel2 = s3(tecto.level2), TectoUnit = s3(tecto.unit),
        QuaternaryMap = s3(Int.(tecto.quaternary)), IceThickness = s3(I_s.ice), WaterDepth = s3(I_s.water),
        BaseConsolidatedSediments = s3(I_s.base_cs), UpperLowerCrust = s3(I_s.conrad),
        MohoEuropean = s3(I_s.moho_eu), MohoAdriatic = s3(I_s.moho_ad),
    ))

    # ---------------- 3D grid ----------------
    maps = valais_model_maps(r; dx, z, fine_band, dz_fine, dz_max_up, dz_max_down, growth, morcles, min_fill, glaciers, lakes,
                             synthetic_fill)
    z = maps.z
    nx, ny, nz = length(maps.x), length(maps.y), length(z)
    @info "3D grid: $(nx) × $(ny) × $(nz) = $(round(nx*ny*nz/1e6, digits=1)) M cells"
    fields = valais_model_block(maps; velocities, temperature, air_value)
    X, Y, Zg = xyz_grid(maps.x, maps.y, z)
    model = CartData(X, Y, Zg, fields)

    if write
        mkpath(outdir)
        write_paraview(surface, joinpath(outdir, "valais_surface"))
        write_paraview(model, joinpath(outdir, "valais_model"))
        _write_legend(joinpath(outdir, "legend.csv"), tecto)
        writedlm(joinpath(outdir, "z_levels_km.txt"), z)
    end
    return (; surface, model, z, tecto)
end

function _write_legend(file, t::TectonicMap)
    open(file, "w") do io
        println(io, "field,code,name")
        for (field, names) in (("TectoLevel1", t.names1), ("TectoLevel2", t.names2), ("TectoUnit", t.names_unit))
            for (i, n) in enumerate(names)
                println(io, field, ",", i, ",\"", n, "\"")
            end
        end
        for (n, p) in pairs(PHASES)
            println(io, "Phases,", p, ",", n)
        end
        for (i, n) in enumerate(MORCLES_UNITS)
            println(io, "MorclesUnit,", i, ",", n)
        end
    end
end

"""
    cartdata_to_geodata(d::CartData) -> GeoData

Convert a `CartData` in LV95 km coordinates to a `GeoData` (lon, lat, depth in km), e.g. to
combine it with seismic tomography or other GeophysicalModelGenerator datasets.
"""
function cartdata_to_geodata(d::CartData)
    lon, lat = lv95_to_lonlat(NumValue(d.x), NumValue(d.y))
    return GeoData(lon, lat, NumValue(d.z), d.fields)
end
