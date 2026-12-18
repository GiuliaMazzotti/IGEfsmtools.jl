using CSV, DataFrames, CairoMakie, Dates

bias(sim, obs) = nanmean(sim .- obs)
rmse(sim, obs) = sqrt(nanmean((sim .- obs) .^ 2))
r2(sim, obs)   = nancor(obs, sim)^2
factor(sim_max_hs, obs_max_hs) = nanmean(obs_max_hs ./ sim_max_hs)

cfg_name(l::Tuple) = string(first(l))
cfg_name(l)        = string(l)
cfg_id(l::Tuple)   = string(last(l))
cfg_id(l)          = string(l)

# **************************************
# Year convention: Aug 1 06:00 -> Aug 1 05:00, labelled by the STARTING year
# (2010 = Aug 2010 -> Jul 2011). Define it once and reuse it everywhere,
# including the simulation (kcol).
hyear(t) = Dates.year(t - Month(7) - Hour(6))
hyear(t) = Dates.year.(t .- Month(7) .- Hour(6)) 

# **************************************
# Core: annual max per station. yearfun = Dates.year (calendar) or hyear.
function max_hs(times, data; yearfun = hyear)
    yr    = yearfun.(times)
    years = unique(yr)
    maxs  = fill(NaN, length(years), size(data, 2))
    rows  = zeros(Int, length(years), size(data, 2))     # global row of the max, 0 = no data
    for (iy, y) in enumerate(years)
        r = findall(==(y), yr)
        for j in axes(data, 2)
            col   = @view data[r, j]
            valid = findall(!isnan, col)
            isempty(valid) && continue
            k = valid[argmax(col[valid])]
            maxs[iy, j] = col[k]
            rows[iy, j] = r[k]
        end
    end
    return maxs, rows, years
end

# mode = :own_max  -> obs annual max vs sim annual max
# mode = :obs_date -> obs annual max vs sim value on the day of the obs max
function yearly_pairs(al; mode = :own_max, yearfun = hyear)
    @infiltrate
    obs_max, rows, years = max_hs(al.times, al.obs_aligned; yearfun)
    obs_max = obs_max ./ 100                                   # cm -> m
    if mode == :own_max
        sim_max, _, _ = max_hs(al.times, Float64.(al.sim_aligned); yearfun)
    elseif mode == :obs_date
        sim_max = fill(NaN, size(rows))
        for j in axes(rows, 2), iy in axes(rows, 1)
            rows[iy, j] > 0 && (sim_max[iy, j] = Float64(al.sim_aligned[rows[iy, j], j]))
        end
    else
        error("mode must be :own_max or :obs_date")
    end
    return obs_max, sim_max, years
end

# backward-compatible wrappers
max_pairs(al; kw...)      = yearly_pairs(al; mode = :own_max,  kw...)
max_pairs_date(al; kw...) = yearly_pairs(al; mode = :obs_date, kw...)


## *************************************
# ****** Max hs factor computing *******
# **************************************
# 1. HS factor per year, per group (usually a station), for one config.
#    Both factors are stored; `factor` is the one selected by `mode`.
function max_hs_factors(obs, sim, config; groups, yearfun = hyear, tol = 0.0, min_obs_days = 0, fmin = 1e-3, fmax = 5.0)
    al = align_data(obs, daily_mean(sim))
    obs_max, sim_own,  years = yearly_pairs(al; mode = :own_max,  yearfun)
    _,       sim_date, _     = yearly_pairs(al; mode = :obs_date, yearfun)

    # number of valid obs days per season (to drop incomplete seasons)
    yr   = yearfun.(al.times)
    nobs = [count(!isnan, @view al.obs_aligned[yr .== y, j]) for y in years, j in axes(al.obs_aligned, 2)]

    isvalid(sim) = .!isnan.(obs_max) .& .!isnan.(sim) .&
                   .!((obs_max .<= tol) .& (sim .<= tol)) .& (sim .> 0) .& (nobs .>= min_obs_days)
    v_own, v_date = isvalid(sim_own), isvalid(sim_date)

    bounded(f) = (fmin < f < fmax) ? f : 1.0

    rows = NamedTuple[]
    for (title, sel) in groups
        M = cell_mask(sel, al.altitudes, al.ids, years)
        for c in findall(M)                                    # all years x stations of the group
            f_own  = v_own[c]  ? bounded(obs_max[c] / sim_own[c])  : 1.0
            f_date = v_date[c] ? bounded(obs_max[c] / sim_date[c]) : 1.0
            push!(rows, (config = cfg_name(config), run_id = cfg_id(config), group = title,
                         year = years[c[1]], id = al.ids[c[2]], n_obs_days = nobs[c],
                         obs_max = obs_max[c], sim_max_own = sim_own[c], sim_at_obs_date = sim_date[c],
                         factor_own = f_own, factor_date = f_date))
        end
    end
    isempty(rows) && error("No data matches the requested groups")
    return DataFrame(rows)
end

max_hs_factors_runs(obs, sims; kwargs...) =
    reduce(vcat, [max_hs_factors(obs, sim, config; kwargs...) for (config, sim) in sims])


## *************************************
# ***** In runs metrics computing ******
# **************************************
# 1. Daily-series metrics per station, per config, averaged over time
function station_metrics(obs, sim, config, run_id; min_days = 30, tol = 0.0)
    al = align_data(obs, daily_mean(sim))

    rows = map(eachindex(al.ids)) do j
        o = al.obs_aligned[:, j] ./ 100
        s = Float64.(al.sim_aligned[:, j])
        keep = [!isnan(o[i]) && !isnan(s[i]) && !(o[i] <= tol && s[i] <= tol) for i in eachindex(o)]
        o, s = o[keep], s[keep]
        n = length(o); ok = n >= min_days

        (config = cfg_name(config), run_id = cfg_id(run_id), id = al.ids[j], altitude = al.altitudes[j], massif = al.massifs[j],
         band_lo = 500 * floor(Int, al.altitudes[j] / 500), n_days = n,
         rmse = ok ? rmse(s, o) : NaN, 
         bias = ok ? bias(s, o) : NaN, 
         r2 = ok ? r2(s, o) : NaN)
    end
    return DataFrame(rows)
end

# 2. Daily-series metrics per year, per station, per config
function station_yearly_metrics(obs, sim, config, run_id; yearfun = hyear, min_days = 30, tol = 0.0)
    al = align_data(obs, daily_mean(sim))
    yr = yearfun.(al.times)

    rows = NamedTuple[]
    for j in eachindex(al.ids), y in unique(yr)
        r = findall(==(y), yr)
        o = al.obs_aligned[r, j] ./ 100
        s = Float64.(al.sim_aligned[r, j])
        keep = [!isnan(o[i]) && !isnan(s[i]) && !(o[i] <= tol && s[i] <= tol) for i in eachindex(o)] # removes data where both sim and obs are at 0
        o, s = o[keep], s[keep]
        n  = length(o)
        ok = n >= min_days
        push!(rows, (config = cfg_name(config), run_id = cfg_id(run_id), id = al.ids[j],
                     altitude = al.altitudes[j], massif = al.massifs[j], year = y, band_lo = 500 * floor(Int, al.altitudes[j] / 500), n_days = n,
                     rmse = ok ? rmse(s, o) : NaN,
                     bias = ok ? bias(s, o) : NaN,
                     r2   = ok ? r2(s, o)   : NaN))
    end
    return DataFrame(rows)
end

station_year_metrics_runs(obs, sims; kwargs...) =
    reduce(vcat, [station_yearly_metrics(obs, sim, config, run_id; kwargs...) for (config, sim) in sims])


## *************************************
# ****** Best metrics selection *******
# **************************************
function best_sims_per_station_per_year(metrics_path, sims; n = 1, col = :bias, by_abs = true)
    df = CSV.read(metrics_path, DataFrame; types = Dict(:run_id => String))
    df = filter(r -> !ismissing(r[col]) && !isnan(r[col]), df)
    by_abs && (df[!, col] = abs.(df[!, col]))

    # config -> sim, from the labels of `sims`
    # by_cfg = Dict(string(l)[5:end] => s for (l, s) in sims) # for loaded sims
    by_cfg = Dict(i => s for ((l, i), s) in sims)             # for sims in run
    getrun(r) = get(by_cfg, String(r.run_id), nothing)

    df = filter(r -> !isnothing(getrun(r)), df)
    isempty(df) && error("No row of $metrics_path matches a sim in `sims`")

    out = Dict{Tuple{Int, Int}, Vector{Pair{String, Any}}}()   # (id, year) => n best sims
    ranking = DataFrame[]
    for g in groupby(df, [:id, :year])
        g = sort(g, col)
        g = g[1:min(n, nrow(g)), :]
        id, yr = Int(g.id[1]), Int(g.year[1])
        sel = Pair{String, Any}[]
        for (k, r) in enumerate(eachrow(g))
            s = getrun(r)
            j = findfirst(==(id), s.id)
            isnothing(j) && continue
            sub = (time = s.time, data = s.data[:, j:j], id = [id],
                   alt = [s.alt[j]], name = [s.name[j]], massif = [s.massif[j]])
            push!(sel, "#$k $(r.config) ($(round(r[col], digits = 3)))" => sub)
        end
        out[(id, yr)] = sel
        g.rank = 1:nrow(g)
        push!(ranking, g[:, [:id, :year, :config, :run_id, :altitude, :massif, col, :rank]])
    end
    return out, reduce(vcat, ranking)
end