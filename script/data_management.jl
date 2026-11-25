using CSV
using DataFrames
using NaNStatistics
using Dates
using Statistics
using NCDatasets

# **************************************
# Load obs
# ********************************
# **** Datetime management ****
function datenum2datetime(matlab_datenum)
    # MATLAB datenum for Unix epoch (Jan 1, 1970) is 719529
    unix_offset = 719529
    days_since_unix = matlab_datenum - unix_offset

    return DateTime(1970, 1, 1) + Millisecond(round(Int, days_since_unix * 86400000))
end

function datetime2datenum(dt::DateTime)
    # MATLAB datenum for Unix epoch (Jan 1, 1970) is 719529
    unix_offset = 719529
    days_since_unix = (dt - DateTime(1970, 1, 1)).value / 86400000  # milliseconds to days

    return unix_offset + days_since_unix
end

# **** Loading ****
function load_mdw_data(filepath::String, layer::Int = 1)
    if !isfile(filepath)
        error("File not found: $filepath")
    end

    mdw = matread(filepath)

    time = datenum2datetime.(mdw["MDW"]["MDW_data"][layer]["dobj"]["time"])
    acro = mdw["MDW"]["MDW_data"][layer]["dobj"]["data_info"]["acro"]
    x = mdw["MDW"]["MDW_data"][layer]["dobj"]["data_info"]["x"]
    y = mdw["MDW"]["MDW_data"][layer]["dobj"]["data_info"]["y"]
    z = mdw["MDW"]["MDW_data"][layer]["dobj"]["data_info"]["z"]
    data = mdw["MDW"]["MDW_data"][layer]["dobj"]["data"][:, :, 1]
    sel_stats = mdw["MDW"]["MDW_settings"][layer]["stats"]
    nodata_value = mdw["MDW"]["MDW_data"][layer]["dobj"]["data_info"]["nan_value"]

    attributes = Dict(
        "acro" => acro,
        "sel_stats" => sel_stats,
        "x" => x,
        "y" => y,
        "z" => z,
        "nodata_value" => nodata_value,
    )

    return (time = time, data = data, attributes = attributes)
end

function load_csv_data(filepath::String)
    obs = CSV.read(filepath, DataFrame; header =[:id, :time, :HTN, :type_nivo], dateformat = "yyyy-mm-dd-HH-MM")
    return obs
end


# **************************************
# Load sims
# **************************************
function load_sim(path)
    NCDataset(path) do ds
        (
            time   = Vector{DateTime}(ds["time"][:]),
            data   = coalesce.(Array(ds["snowdepth"][:, :]), NaN32),  # plain Matrix{Float32}
            id     = Int.(ds["station"][:]),
            alt    = Float64.(ds["ZS"][:]),
            name   = String.(ds["name"][:]),
            massif = ds["massif"][:],
        )
    end
end

function load_sims(paths)
    sims = Pair{String, Any}[]
    for p in paths
        label, path = p isa Pair ? (String(first(p)), String(last(p))) :
                                   (splitext(basename(String(p)))[1], String(p))
        isfile(path) || error("File not found: $path")
        push!(sims, label => load_sim(path))
    end
    return sims
end

function load_sims_dir(dir; pattern = r"^sim_.*\.nc$")
    files = sort(filter(f -> occursin(pattern, f), readdir(dir)))
    load_sims([joinpath(dir, f) for f in files])
end


# **************************************
# Treats data
# **************************************
function daily_mean(sim)
    uniq_time = .!nonunique(DataFrame(t = sim.time)) 
    sim_time = sim.time[uniq_time]
    sim_data = sim.data[uniq_time, :]

    days = unique(Date.(sim_time))
    i_days = indexin(days, Date.(sim_time))

    daily_data = Matrix{Union{Missing, Float64}}(missing, length(i_days), length(sim_data[1,:])) 
    for d in eachindex(i_days)
        if d != length(i_days)
            daily_data[d, :] = mean(sim_data[i_days[d]:i_days[d+1]-1, :]; dims = 1)
        else
            daily_data[d, :] = mean(sim_data[i_days[d]:end, :]; dims = 1)
        end
    end

    sim_daily = merge(sim, (time = Union{Missing, DateTime}[DateTime(d) + Hour(6) for d in days], data = daily_data,))
    return sim_daily
end

# **** Max HS computing ****
function max_hs(times, data)
    yr    = Dates.year.(times)
    years = unique(yr)
    maxs = fill(NaN, length(years), size(data, 2))
    rows = zeros(Int, length(years), size(data, 2))     # global row index of the max, 0 = no data
    for (iy, y) in enumerate(years)
        r = findall(==(y), yr)
        for j in axes(data, 2)
            col = @view data[r, j]
            valid = findall(!isnan, col)
            isempty(valid) && continue
            k = valid[argmax(col[valid])]
            maxs[iy, j] = col[k]
            rows[iy, j] = r[k]
        end
    end
    return maxs, rows, years
end

# **** Aligning obs/sims ****
function align_data(obs, sim)

    if :attributes in fieldnames(typeof(obs))
        # match stations
        qc = vec(obs.attributes["sel_stats"])
        obs_id = vec(obs.attributes["acro"])
        sim_id = sim.id
        obs_set = Set(obs_id)
        sim_set = Set(sim_id)
        id = sort!([a for a in parse.(Int, qc) if a in parse.(Int, obs_set) && a in sim_set])
        i_obs = indexin(id, parse.(Int, obs_id))
        
        # match time
        times = sort(intersect(obs.time, collect(skipmissing(vec(sim.time)))))
        t_obs = indexin(times, vec(obs.time))

        # align obs
        obs_aligned = obs.data[t_obs, i_obs]

        # handle missing data
        i_missing = obs_aligned .== obs.attributes["nodata_value"]
        obs_aligned[i_missing] .= NaN
    else
        # match stations
        id = sort(intersect(obs.id, sim.id))
        i_dict = Dict(i => k for (k, i) in enumerate(id))

        # match time
        times = sort(intersect(obs.time, collect(skipmissing(vec(sim.time)))))
        t_obs = indexin(times, vec(obs.time))
        t_dict = Dict(t => k for (k, t) in enumerate(times))

        obs_sub = subset(obs,
           :id   => ByRow(in(id)),
           :time => ByRow(in(times)))

        # final rows 
        if isempty(obs_sub)
            error("No observations available")
        end

        # align obs
        obs_aligned = Matrix{Union{Missing, Float64}}(missing, length(times), length(id))
        for r in eachrow(obs_sub)
            obs_aligned[t_dict[r.time], i_dict[r.id]] = r.HTN
        end

        obs_aligned = coalesce.(obs_aligned, NaN)
    end

    i_sim = indexin(id, sim.id)
    found = .!isnothing.(i_sim)
    i_sim  = Int.(i_sim[found])       
    
    t_sim = indexin(times, vec(sim.time))
    sim_aligned = disallowmissing(sim.data[t_sim, i_sim])

    altitudes = vec(sim.alt)[i_sim]
    massifs = vec(sim.massif)[i_sim]

    return (times = times, obs_aligned = obs_aligned, sim_aligned = sim_aligned, altitudes = altitudes, massifs = massifs, ids = id)

end

# **************************************
# Groups builders
# **************************************
# periods = [(1994, 2003), (2004, 2013), ...] (inclusive, on the calendar year of the annual max)
year_groups(periods) = [("$(a)–$(b)", (alt, ids, yrs) -> (a .<= yrs .<= b) .& trues(1, length(ids)))
                        for (a, b) in periods]

# one group per year
each_year_groups(years) = [(string(y), (alt, ids, yrs) -> (yrs .== y) .& trues(1, length(ids)))
                           for y in years]

# combine a station group with a year group (intersection)
both(g1, g2) = ("$(g1[1]), $(g2[1])",
                (alt, ids, yrs) -> cell_mask(g1[2], alt, ids, yrs) .& cell_mask(g2[2], alt, ids, yrs))

band_groups(bands) = [("$(lo)–$(hi) m", (alt, ids) -> lo .<= alt .< hi) for (lo, hi) in bands]

massif_groups(massif_of, massifs; names = Dict{Int,String}()) =
    [(get(names, m, "Massif $m"), (alt, ids) -> BitVector([isequal(get(massif_of, i, missing), m) for i in ids])) for m in massifs]

# names : Dict station id => name
station_groups(station_ids, names_of) =
    [("$(get(names_of, id, "?"))", (alt, ids) -> ids .== id) for id in station_ids]

# select(alt, ids) -> station mask   |   select(alt, ids, years) -> station mask or years×stations mask
function cell_mask(select, alt, ids, years)
    m = applicable(select, alt, ids, years) ? select(alt, ids, years) : select(alt, ids)
    m isa AbstractMatrix && return Matrix{Bool}(m)
    return repeat(reshape(Bool.(m), 1, :), length(years), 1)   # same stations for every year
end