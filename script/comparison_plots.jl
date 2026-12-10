# Helper functions for comparing FSM point simulations against observed snow depth.

using CSV
using DataFrames
using NaNStatistics
using Dates
using Statistics
using CairoMakie
CairoMakie.activate!()

# **************************************
# Plots times series
# **************************************
function finalize_band_figure!(f, state)
    foreach(ax -> axislegend(ax; position = :rt), state.axes)
    colsize!(f.layout, 2, Fixed(180))
    linkxaxes!(state.axes...)
    foreach(ax -> hidexdecorations!(ax; ticks = false, grid = false), state.axes[1:end-1])
    state.axes[end].xlabel = "time"
    return f
end

# **************************************
# Plots time series of the mean values of the different stations grouped by "groups" selection (alt, massif, station, year...) 
# => (mean over stations : if group=alt_bands, mean per station / if group=station, no mean)
# Produces one plot with all the groups (different axes) each axes containing all sims (ie all config)
function plot_runs(obs, sims; groups, fsize = (2000, 2500), tol = 0.0, min_days = 30)
    al = align_data(obs, daily_mean(last(first(sims))))
    groups = filter(g -> any(g[2](al.altitudes, al.ids)), groups)
    isempty(groups) && error("No station matches the requested groups")

    f = Figure(size = fsize)
    axes, stats = Axis[], GridLayout[]

    for (k, (label, sim)) in enumerate(sims)
        al = align_data(obs, daily_mean(sim))
        color = Makie.wong_colors()[mod1(k, 7)]

        for (g, (title, select)) in enumerate(groups)
            mask = select(al.altitudes, al.ids)
            obs_g = al.obs_aligned[:, mask] ./ 100
            sim_g = al.sim_aligned[:, mask]
            # sim_g[isnan.(obs_g)] .= NaN # compare only where obs exist

            obs_mean = vec(nanmean(obs_g; dims = 2))
            sim_mean = Float64.(vec(nanmean(sim_g; dims = 2)))

            if k == 1
                n = count(mask)
                ax = Axis(f[g, 1]; ylabel = "HS [m]", title = n > 1 ? "$title (n=$n)" : title)
                lines!(ax, al.times, obs_mean; label = "obs", color = :black, linewidth = 2.5)
                push!(axes, ax)
                push!(stats, GridLayout(f[g, 2]; tellheight = false, valign = :top))
            end
            lines!(axes[g], al.times, sim_mean; label = label, color = color)

            # stats: same stations on both sides, then group mean
            o, s = copy(obs_g), copy(sim_g)
            bad = isnan.(o) .| isnan.(s)
            o[bad] .= NaN; s[bad] .= NaN
            obs_mean = vec(nanmean(o; dims = 2))
            sim_mean = vec(nanmean(s; dims = 2))

            keep = .!isnan.(obs_mean) .& .!isnan.(sim_mean) .& .!((obs_mean .<= tol) .& (sim_mean .<= tol))
            om, sm = obs_mean[keep], sim_mean[keep]

            stat_text = if length(om) >= min_days
                "$(label)\n" *
                "RMSE: $(round(rmse(sm, om), digits = 3)) m, " *
                "Bias: $(round(bias(sm, om), digits = 3)) m, " *
                "R²:   $(round(r2(sm, om), digits = 3))"
            else
                "$(label)\nnot enough days ($(length(om)))"
            end
            Label(stats[g][k, 1], stat_text; color = color, halign = :left, justification = :left, tellwidth = false)
        end
    end

    finalize_band_figure!(f, (axes = axes, stats = stats))
    return f
end

# **************************************
# Plots time series of the mean values of the different stations grouped by "groups" selection (alt, massif, station, year...)
# IDEM plot_runs
# Allows to choose the period that is plotted 
function plot_year_runs(obs, sims; groups, period = (nothing, nothing), fsize = (1400, 600), tol = 0.0, min_days = 30)
    t0, t1 = period     # e.g. (Date(2010, 8, 1), Date(2011, 7, 31)); `nothing` = no bound

    # align each sim once
    als = [label[1] => align_data(obs, daily_mean(sim)) for (label, sim) in sims]

    # keep only the groups that select at least one station
    al1 = last(first(als))
    groups = filter(g -> any(g[2](al1.altitudes, al1.ids)), groups)
    isempty(groups) && error("No station matches the requested groups")

    in_period(t) = (isnothing(t0) || t >= DateTime(t0)) && (isnothing(t1) || t <= DateTime(t1))

    figs = Pair{String, Figure}[]
    for (title, select) in groups
        n = count(select(al1.altitudes, al1.ids))

        f = Figure(size = fsize)
        ax = Axis(f[1, 1]; ylabel = "HS [m]", title = n > 1 ? "$title (n=$n)" : title)
        stats = GridLayout(f[1, 2]; tellheight = false, valign = :top)

        for (k, (label, al)) in enumerate(als)
            color = Makie.wong_colors()[mod1(k, 7)]
            mask = select(al.altitudes, al.ids)
            tm = in_period.(al.times)
            any(tm) || error("No data in the requested period for $label")

            times = al.times[tm]
            obs_g = al.obs_aligned[tm, mask] ./ 100
            sim_g = al.sim_aligned[tm, mask]

            # curves: all days
            obs_curve = vec(nanmean(obs_g; dims = 2))
            sim_curve = vec(nanmean(sim_g; dims = 2))
            k == 1 && lines!(ax, times, obs_curve; label = "obs", color = :black, linewidth = 2.5)
            lines!(ax, times, sim_curve; label = string(label), color = color)

            o, s = copy(obs_g), copy(sim_g)
            bad = isnan.(o) .| isnan.(s)
            o[bad] .= NaN; s[bad] .= NaN
            obs_mean = vec(nanmean(o; dims = 2))
            sim_mean = vec(nanmean(s; dims = 2))

            keep = .!isnan.(obs_mean) .& .!isnan.(sim_mean) .& .!((obs_mean .<= tol) .& (sim_mean .<= tol))
            om, sm = obs_mean[keep], sim_mean[keep]

            stat_text = if length(om) >= min_days
                "$(label)\n" *
                "RMSE: $(round(rmse(sm, om), digits = 3)) m,\n" *
                "Bias: $(round(bias(sm, om), digits = 3)) m,\n" *
                "R²:   $(round(r2(sm, om), digits = 3))"
            else
                "$(label)\nnot enough days ($(length(om)))"
            end
            Label(stats[k, 1], stat_text; color = color, halign = :left, justification = :left, tellwidth = false)
        end

        finalize_band_figure!(f, (axes = [ax], stats = [stats]))
        push!(figs, title => f)
    end
    return figs
end

# **************************************
# Plots metrics
# **************************************
# Plots boxplot of the metric values of the different stations grouped by "groups" selection (alt, massif, station, year...) per sim (ie per config)
# Produces one plot one axe with all the sims all the groups (nb boxplot = nb groups x nb sims, ie good to plot 1/2 sims)
function boxplot_metric(metrics_path; col = :bias, groups = nothing)
    metrics = CSV.read(metrics_path, DataFrame)
    df = filter(r -> !ismissing(r[col]) && !isnan(r[col]), metrics)
    configs = unique(df.config)                       # keeps the run order

    # one subset per group, tagged with its index (same rule as heatmap_metrics)
    if isnothing(groups)
        df.grp = fill(1, nrow(df))
        titles = [""]
    else
        parts = DataFrame[]
        titles = String[]
        for (title, select) in groups
            m = collect(Bool, select(df.altitude, df.id))
            any(m) || continue                        # drop groups with no station
            sub = df[m, :]
            sub.grp = fill(length(titles) + 1, nrow(sub))
            push!(parts, sub)
            push!(titles, title)
        end
        isempty(parts) && error("No station matches the requested groups")
        df = reduce(vcat, parts)                      # a station in two groups appears in both
    end

    x = Int.(indexin(df.config, configs))

    f = Figure(size = (1000, 500))
    ax = Axis(f[1, 1]; xticks = (1:length(configs), configs), ylabel = string(col),
              xticklabelrotation = π / 6)

    if isnothing(groups)
        boxplot!(ax, x, df[!, col])
    else
        cols = cgrad(:viridis, max(length(titles), 2); categorical = true)
        boxplot!(ax, x, df[!, col]; dodge = df.grp, color = cols[df.grp])
        Legend(f[1, 2], [PolyElement(color = cols[i]) for i in eachindex(titles)],
               titles, "Group")
    end

    col == :bias && hlines!(ax, 0; color = :black, linestyle = :dash)
    return f
end

# **************************************
# Plots ensemble metrics
# **************************************
function natkey(s)
    s = String(s)
    m = match(r"-?\d+\.?\d*", s)
    v = !isnothing(m) ? parse(Float64, m.match) :
        startswith(s, "precip") ? 100.0 : -Inf     # "precip" = 100 %
    return (v, s)
end
nsort(v) = sort(unique(v); by = natkey)

# **************************************
# Plots heatmap of the mean metrics over all simulations, all groups seperated by param (precip, z0, albedo)
# Produces one plot with nb_of_param3-axes, each axes nb_of_param1-abcisse_values x nb_of_param2-ordonnée-values 
# Useful to plot one sim (ie one config) at a time (loop over all sims)
function heatmap_metrics_ensemble(metrics_path; col = :bias, groups = nothing, years = nothing,
                                xpart = 2, ypart = 1, ncols = 3, panel = (480, 420))
    metrics = CSV.read(metrics_path, DataFrame)
    df = filter(r -> !ismissing(r[col]) && !isnan(r[col]), metrics) 
    isnothing(years) || (df = filter(:year => in(years), df))
    isempty(df) && error("No data for years = $years")
    df = filter(:config => c -> length(split(c, "|")) > 1, df)

    parts = [String.(strip.(split(c, "|"))) for c in df.config]
    # parts = [strip.(split(c, "|")) for c in df.config]
    np    = maximum(length.(parts))
    # parts = [length(p) < np ? vcat(p, fill("default", np - length(p))) : p for p in parts]
    fparts = setdiff(1:np, (xpart, ypart))
    # np = length(first(parts))
    all(p -> length(p) == np, parts) || error("Configs have different numbers of parts")
    fparts = setdiff(1:np, (xpart, ypart))
    df.px = [p[xpart] for p in parts]
    df.py = [p[ypart] for p in parts]
    df.pf = [isempty(fparts) ? "" : join(p[fparts], " | ") for p in parts]

    xs, ys, fs = nsort(df.px), nsort(df.py), nsort(df.pf)

    subsets = isnothing(groups) ? [("", df)] :
        [(title, df[collect(Bool, sel(df.altitude, df.id)), :]) for (title, sel) in groups]
    subsets = filter(s -> !isempty(s[2]), subsets)
    isempty(subsets) && error("No station matches the requested groups")

    function matrix1(sub)
        agg = combine(groupby(sub, [:px, :py]), col => mean => :val)
        Z = fill(NaN, length(xs), length(ys))
        for r in eachrow(agg)
            Z[findfirst(==(r.px), xs), findfirst(==(r.py), ys)] = r.val
        end
        return Z
    end

    label = uppercase(String(col))

    # flat list of panels (title, matrix), then laid out as a grid
    panels = Tuple{String, Matrix{Float64}}[]
    for (gtitle, sub) in subsets, f in fs
        sf = filter(:pf => ==(f), sub)
        isempty(sf) && continue
        t = join(filter(!isempty, [label, gtitle, f]), ", ") * " (n=$(length(unique(sf.id))))"
        push!(panels, (t, matrix1(sf)))
    end

    signed = col == :bias
    allv   = filter(!isnan, vcat([vec(Z) for (_, Z) in panels]...))
    crange = signed ? (maximum(abs, allv) |> m -> (-m, m)) : extrema(allv)
    cmap   = signed ? :RdBu : :viridis

    n  = length(panels)
    nc = min(ncols, n)
    nr = cld(n, nc)
    fig1 = Figure(size = (nc * panel[1] + 120, nr * panel[2]))

    local hm1
    for (k, (title, Z)) in enumerate(panels)
        ax1 = Axis(fig1[cld(k, nc), mod1(k, nc)]; title = title,
                   xticks = (1:length(xs), xs), yticks = (1:length(ys), ys),
                   xticklabelrotation = π/4)
        hm1 = heatmap!(ax1, 1:length(xs), 1:length(ys), Z;
                       colormap = cmap, colorrange = crange, nan_color = :lightgray)
        for i in eachindex(xs), j in eachindex(ys)
            isnan(Z[i, j]) && continue
            text!(ax1, i, j; text = string(round(Z[i, j]; digits = 2)), fontsize = 11,
                  align = (:center, :center), color = signed ? :black : :white)
        end
    end
    Colorbar(fig1[:, nc + 1], hm1; label = label)
    return fig1
end

# **************************************
# Plots heatmap of the mean metrics over all simulations, all params seperated by station, years
# Produces one plot, one axe (stations x years)
# Useful to plot (i) one sim (ie one config) (ii) best config (per station, per year)
function heatmap_metaanalysis(metrics_path; col = :bias, panel = (2500, 1500))
    metrics = CSV.read(metrics_path, DataFrame)
    df = dropmissing(metrics, col)
    df = filter(r -> !isnan(r[col]), df)

    agg = combine(groupby(df, [:id, :year]), col => mean => :val)

    ids  = sort(unique(agg.id))
    yrs  = sort(unique(agg.year))
    iidx = Dict(i => ix for (ix, i) in enumerate(ids))
    yidx = Dict(y => iy for (iy, y) in enumerate(yrs))

    Z = fill(NaN, length(ids), length(yrs))
    for r in eachrow(agg)
        Z[iidx[r.id], yidx[r.year]] = r.val
    end

    signed = col == :bias
    m = maximum(abs, filter(!isnan, Z))
    crange = signed ? (-m, m) : extrema(filter(!isnan, Z))
    cmap = signed ? :RdBu : :viridis

    fig = Figure(size = panel)
    ax = Axis(fig[1, 1];
            xlabel = "id", ylabel = "year",
            xticks = (eachindex(ids), string.(ids)),
            yticks = (eachindex(yrs), string.(yrs)),
            xticklabelrotation = π/4)
    hm = heatmap!(ax, Z; colormap = cmap, colorrange = crange, nan_color = :lightgray) #crange #(0, 5)
    Colorbar(fig[1, 2], hm; label = uppercase(String(col)))
    return fig
end

# **************************************
# IDEM heatmap_metaanalysis()
# Groups stations by group (altitude, massif)
# Useful to plot (i) one sim (ie one config) (ii) best config (per station, per year)
function heatmap_metaanalysis_grouped(metrics_path; col = :bias, groupcol = :altitude)
    metrics = CSV.read(metrics_path, DataFrame)
    df = dropmissing(metrics, [col, groupcol])
    df = filter(r -> !isnan(r[col]), df)

    agg = combine(groupby(df, [:id, :year, groupcol]), col => mean => :val)

    gs  = sort(unique(agg[!, groupcol]))
    yrs = sort(unique(agg.year))

    # ids ordered by group so groups stay contiguous
    ids    = Int[]
    counts = Int[]
    for g in gs
        ids_g = sort(unique(agg.id[agg[!, groupcol] .== g]))
        append!(ids, ids_g)
        push!(counts, length(ids_g))
    end
    iidx = Dict(i => ix for (ix, i) in enumerate(ids))
    yidx = Dict(y => iy for (iy, y) in enumerate(yrs))

    Z = fill(NaN, length(ids), length(yrs))
    for r in eachrow(agg)
        Z[iidx[r.id], yidx[r.year]] = r.val
    end

    signed = col == :bias
    m = maximum(abs, filter(!isnan, Z))
    crange = signed ? (-m, m) : extrema(filter(!isnan, Z))
    cmap = signed ? :RdBu : :viridis

    fig = Figure(size = (max(900, 30 * length(ids)) + 80, 620))
    ax = Axis(fig[1, 1];
              xlabel = "id", ylabel = "year",
              xticks = (eachindex(ids), string.(ids)),
              yticks = (eachindex(yrs), string.(yrs)),
              xticklabelrotation = π/4)
    hm = heatmap!(ax, Z; colormap = cmap, colorrange = crange, nan_color = :lightgray)

    # separators + group labels
    edge = 0.5
    for (k, g) in enumerate(gs)
        n = counts[k]
        !isnothing(n) || return
        edge += n
        vlines!(ax, edge; color = :black, linewidth = 2, ymin = 0, ymax = 0.98)
        text!(ax, edge - n/2, length(yrs) + 0.8;
              text = "$groupcol $g (n=$n)", align = (:center, :bottom), fontsize = 12)
    end

    Colorbar(fig[1, 2], hm; label = uppercase(String(col)))
    return fig
end

# **************************************
# Plots the mean metrics over all simulations, all params seperated by station, years
# Produces one plot on safran massif map with stations location with value of the selected metric
# Useful to plot (i) one sim (ie one config) (ii) best config (per station, per year)
function map_metaanalysis(metrics_path, m_shapefile, s_shapefile; col::Symbol = :bias, groupcol = :massif, agg = mean,
                    rank = nothing, years = nothing, cmap = :RdBu, colorrange = nothing, markersize = 8)
    df = CSV.read(metrics_path, DataFrame)
    rank  === nothing || (df = filter(:rank => ==(rank), df))
    years === nothing || (df = filter(:year => in(years), df))
    df = dropmissing(df, :massif)

    df = dropmissing(df, [col, groupcol])
    df = filter(r -> !isnan(r[col]), df)
    isempty(df) && error("Aucune valeur pour $col")

    # une valeur par massif (agg = mean, median, ou une fonction « mode »)
    per_massif = combine(groupby(df, :massif), col => agg => :val, :id => (x -> length(unique(x))) => :n)
    vals = Dict(Int(r.massif) => r.val for r in eachrow(per_massif))
    nst  = Dict(Int(r.massif) => r.n   for r in eachrow(per_massif))

    # une valeur par station (agg = mean, median, ou une fonction « mode »)
    per_station = combine(groupby(df, :id), col => agg => :val, :id => (x -> length(unique(x))) => :n)
    svals = Dict(Int(r.id) => r.val for r in eachrow(per_station))
    snst  = Dict(Int(r.id) => r.n   for r in eachrow(per_station))

    # station coordinates, taken from the geometry (same CRS as the massif layer is assumed)
    geoms = s_shapefile[:, 1]
    sx  = [ArchGDAL.getx(g, 0) for g in geoms]
    sy  = [ArchGDAL.gety(g, 0) for g in geoms]
    sid = Int.(s_shapefile.ID)
    has = [haskey(svals, i) for i in sid]

    # une couleur par polygone, NaN si le massif n'a pas de donnée
    nums   = Int.(m_shapefile.massif_num)
    colors = [get(vals, m, NaN) for m in nums]

    signed = col == :bias
    m = maximum(abs, filter(!isnan, colors))
    crange = signed ? (-m, m) : extrema(filter(!isnan, colors))
    cmap = signed ? :RdBu : :viridis

    fig = Figure(size = (900, 700))
    ax  = Axis(fig[1, 1]; aspect = DataAspect())
    plt = poly!(ax, m_shapefile[:, 1]; color = colors, colormap = cmap, colorrange = crange,
                nan_color = :lightgray, strokecolor = :black, strokewidth = 0.5)
    scatter!(ax, sx[has], sy[has]; color = [svals[i] for i in sid[has]], colormap = cmap, 
            colorrange = crange, strokecolor = :black, strokewidth = 1, markersize = markersize)
    Colorbar(fig[1, 2], plt; label = string(col))
    return fig, per_massif
end

# **************************************
# Plots best config params values
# **************************************
# Valeurs par défaut quand le paramètre n'est pas précisé dans la config
const PARAM_DEFAULTS = (precip = 100.0, z0 = 0.002, adm = 100.0, adc = 1000.0, amin = 0.6)

function parse_config(cfg)
    p = Dict(pairs(PARAM_DEFAULTS))
    for part in strip.(split(String(cfg), "|"))
        if (m = match(r"^precip(\d*\.?\d+)%$", part)) !== nothing
            p[:precip] = parse(Float64, m.captures[1])      # "precip105%" -> 105
        elseif part == "precip"
            p[:precip] = 100.0
        elseif (m = match(r"^z(\d*\.?\d+)$", part)) !== nothing
            p[:z0] = parse(Float64, m.captures[1])        # "z0.01" -> 0.01
        elseif (m = match(r"^amin(\d*\.?\d+)$", part)) !== nothing
            p[:amin] = parse(Float64, m.captures[1])
        elseif (m = match(r"^alb adm(\d+)$", part)) !== nothing
            p[:adm] = parse(Float64, m.captures[1])
        elseif (m = match(r"^alb adc(\d+)$", part)) !== nothing
            p[:adc] = parse(Float64, m.captures[1])
        elseif part == "alb default"
            # adm = 100, adc = 1000, amin = 0.6 (déjà les défauts)
        else
            @warn "Partie de config non reconnue" part
        end
    end
    return (; p...)     # NamedTuple (precip, z0, adm, adc, amin)
end

# **************************************
# Plots the mean over param values per station per year (ie for precip it gets the mean of all values taken by precip per station per year) 
# Produces one plot, one axe (station x year) with value of the selected param 
# Useful for best sim (ie best config) because it only has one value of param per station per year
function heatmap_params(metrics_path; param::Symbol = :bias, panel = (2500, 1500), cmap = :viridis)
    df = CSV.read(metrics_path, DataFrame)
    df.val = [getproperty(parse_config(c), param) for c in df.config]
    df = filter(r -> !isnan(r.val), df)
    isempty(df) && error("Paramètre $param introuvable dans les configs")

    # si plusieurs configs par (id, year) (n > 1), on prend la moyenne ; avec n = 1, c'est la valeur
    agg = combine(groupby(df, [:id, :year]), :val => mean => :val)

    ids  = sort(unique(agg.id))
    yrs  = sort(unique(agg.year))
    iidx = Dict(i => k for (k, i) in enumerate(ids))
    yidx = Dict(y => k for (k, y) in enumerate(yrs))

    Z = fill(NaN, length(ids), length(yrs))
    for r in eachrow(agg)
        Z[iidx[r.id], yidx[r.year]] = r.val
    end

    fig = Figure(size = panel)
    ax = Axis(fig[1, 1]; xlabel = "id", ylabel = "year", title = "best config: $param",
              xticks = (eachindex(ids), string.(ids)),
              yticks = (eachindex(yrs), string.(yrs)),
              xticklabelrotation = π/4)
    hm = heatmap!(ax, Z; colormap = cmap, nan_color = :lightgray)
    Colorbar(fig[1, 2], hm; label = string(param))
    return fig
end

# **************************************
# IDEM heatmap_params()
# Groups stations by group (altitude (also massif but better map)
# Useful for best sim (ie best config) because it only has one value of param per station per year
function heatmap_params_grouped(metrics_path; param::Symbol = :precip, groupcol = :altitude, bands = nothing, cmap = :viridis, 
                                rank = nothing, agg = mean, mean_height = 2)          # hauteur de la ligne moyenne, en lignes
    df = CSV.read(metrics_path, DataFrame)
    rank === nothing || (df = filter(:rank => ==(rank), df))
    df = dropmissing(df, groupcol)

    df.val = [getproperty(parse_config(c), param) for c in df.config]
    df = filter(r -> !isnan(r.val), df)
    isempty(df) && error("Parameter $param not found in configs")

    if bands === nothing
        df.grp = df[!, groupcol]
    else
        df.grp = [searchsortedlast(bands, a) for a in df[!, groupcol]]
        df = filter(r -> 1 <= r.grp < length(bands), df)
    end
    glabel(g) = bands === nothing ? "$groupcol $g" : "$(bands[g])–$(bands[g+1]) m"

    yearly = combine(groupby(df, [:id, :year, :grp]), :val => mean => :val)
    avg    = combine(groupby(yearly, [:id, :grp]), :val => agg => :val)

    gs  = sort(unique(yearly.grp))
    yrs = sort(unique(yearly.year))

    gval = Dict(g => agg(avg.val[avg.grp .== g]) for g in gs)
    
    ids, counts = Int[], Int[]
    for g in gs
        ids_g = sort(unique(yearly.id[yearly.grp .== g]))
        append!(ids, ids_g)
        push!(counts, length(ids_g))
    end
    iidx = Dict(i => k for (k, i) in enumerate(ids))
    yidx = Dict(y => k for (k, y) in enumerate(yrs))

    N, ny = length(ids), length(yrs)
    Zy = fill(NaN, N, ny)
    for r in eachrow(yearly)
        Zy[iidx[r.id], yidx[r.year]] = r.val
    end
    Zm = fill(NaN, N, 1)
    for r in eachrow(avg)
        Zm[iidx[r.id], 1] = r.val
    end

    crange = extrema(filter(!isnan, vcat(vec(Zy), vec(Zm))))
    crange[1] == crange[2] && (crange = (crange[1] - 0.5, crange[2] + 0.5))

    xe   = collect(0.5:1:N + 0.5)                       # cell edges in x
    ye_y = collect(0.5:1:ny + 0.5)                      # yearly rows: height 1 each
    y0   = ny + 0.5                                     # bottom of the mean row
    y1   = y0 + mean_height                             # top of the mean row

    fig = Figure(size = (max(900, 30 * N) + 80, 660 + 60 * (mean_height - 1)))
    ax = Axis(fig[1, 1]; xlabel = "id", ylabel = "year", title = "best config: $param",
                xticks = (1:N, string.(ids)),
                yticks = (vcat(1:ny, (y0 + y1) / 2), vcat(string.(yrs), "MEAN")),
                xticklabelrotation = π/4)

    hm = heatmap!(ax, xe, ye_y, Zy; colormap = cmap, colorrange = crange, nan_color = :lightgray)
    heatmap!(ax, xe, [y0, y1], Zm; colormap = cmap, colorrange = crange, nan_color = :lightgray)

    # frame around the mean row
    lines!(ax, [0.5, N + 0.5, N + 0.5, 0.5, 0.5], [y0, y0, y1, y1, y0];
            color = :black, linewidth = 3)

    edge = 0.5
    for (k, g) in enumerate(gs)
        n = counts[k]
        edge += n
        k < length(gs) && vlines!(ax, edge; color = :black, linewidth = 2)
        text!(ax, edge - n/2, y1 + 0.3;
            text = "$g",
            align = (:left, :center), rotation = pi/2, fontsize = 12)
    end
    ylims!(ax, 0.5, y1 + 2.5)      # laisse la place pour les deux lignes de texte

    Colorbar(fig[1, 2], hm; label = string(param))
    return fig
end

# **************************************
# Plots the mean over param values per station per year (ie for precip it gets the mean of all values taken by precip per station per year) 
# Produces one plot on safran massif map with stations location with value of the selected param 
# Groups stations by massif
# Useful for best sim (ie best config) because it only has one value of param per station per year
function map_params(metrics_path, m_shapefile, s_shapefile; param::Symbol = :precip, agg = mean,
                    rank = nothing, years = nothing, cmap = :viridis, colorrange = nothing, markersize = 8)
    df = CSV.read(metrics_path, DataFrame)
    rank  === nothing || (df = filter(:rank => ==(rank), df))
    years === nothing || (df = filter(:year => in(years), df))
    df = dropmissing(df, :massif)

    df.val = [getproperty(parse_config(c), param) for c in df.config]
    df = filter(r -> !isnan(r.val), df)
    isempty(df) && error("Aucune valeur pour $param")

    # une valeur par massif (agg = mean, median, ou une fonction « mode »)
    per_massif = combine(groupby(df, :massif), :val => agg => :val, :id => (x -> length(unique(x))) => :n)
    vals = Dict(Int(r.massif) => r.val for r in eachrow(per_massif))
    nst  = Dict(Int(r.massif) => r.n   for r in eachrow(per_massif))

    # une valeur par station (agg = mean, median, ou une fonction « mode »)
    per_station = combine(groupby(df, :id), col => agg => :val, :id => (x -> length(unique(x))) => :n)
    svals = Dict(Int(r.id) => r.val for r in eachrow(per_station))
    snst  = Dict(Int(r.id) => r.n   for r in eachrow(per_station))
    
    # station coordinates, taken from the geometry (same CRS as the massif layer is assumed)
    geoms = s_shapefile[:, 1]
    sx  = [ArchGDAL.getx(g, 0) for g in geoms]
    sy  = [ArchGDAL.gety(g, 0) for g in geoms]
    sid = Int.(s_shapefile.ID)
    has = [haskey(svals, i) for i in sid]

    # une couleur par polygone, NaN si le massif n'a pas de donnée
    nums   = Int.(m_shapefile.massif_num)
    colors = [get(vals, m, NaN) for m in nums]

    fig = Figure(size = (900, 700))
    ax  = Axis(fig[1, 1]; title = "best config: $param", aspect = DataAspect())
    plt = poly!(ax, m_shapefile[:, 1]; color = colors, colormap = cmap,
                nan_color = :lightgray, strokecolor = :black, strokewidth = 0.5)
    scatter!(ax, sx[has], sy[has]; color = [svals[i] for i in sid[has]], colormap = cmap, 
            colorrange = crange, strokecolor = :black, strokewidth = 1, markersize = markersize)
    Colorbar(fig[1, 2], plt; label = string(param))
    return fig, per_massif
end

# **************************************
# IDEM map_params()
# Produces one plot, nb_year-axes on safran massif map with stations location with value of the selected param 
# Groups stations by massif
# Useful for best sim (ie best config) because it only has one value of param per station per year
function map_params_years(metrics_path, m_shapefile, s_shapefile; param::Symbol = :bias, agg = mean, rank = nothing, years = nothing, ncols = 7, panel = (350, 500), cmap = :viridis, colorrange = nothing, markersize = 8)
    df = CSV.read(metrics_path, DataFrame)
    rank  === nothing || (df = filter(:rank => ==(rank), df))
    years === nothing || (df = filter(:year => in(years), df))
    df = dropmissing(df, :massif)

    df.val = [getproperty(parse_config(c), param) for c in df.config]
    df = filter(r -> !isnan(r.val), df)
    isempty(df) && error("No value for $param")

    # one value per (massif, year)
    pm = combine(groupby(df, [:massif, :year]),
                 :val => agg => :val,
                 :id => (x -> length(unique(x))) => :n)
    vals = Dict((Int(r.massif), Int(r.year)) => r.val for r in eachrow(pm))

    # one value per (station, year)
    ps = combine(groupby(df, [:id, :year]), :val => agg => :val)
    svals = Dict((Int(r.id), Int(r.year)) => r.val for r in eachrow(ps))

    # station coordinates, taken from the geometry (same CRS as the massif layer is assumed)
    geoms = s_shapefile[:, 1]
    sx  = [ArchGDAL.getx(g, 0) for g in geoms]
    sy  = [ArchGDAL.gety(g, 0) for g in geoms]
    sid = Int.(s_shapefile.ID)

    yrs  = sort(unique(pm.year))
    nums = Int.(m_shapefile.massif_num)

    crange = colorrange === nothing ? extrema(vcat(pm.val, ps.val)) : colorrange
    crange[1] == crange[2] && (crange = (crange[1] - 0.5, crange[2] + 0.5))

    n  = length(yrs)
    nc = min(ncols, n)
    nr = cld(n, nc)
    fig = Figure(size = (nc * panel[1] + 120, nr * panel[2]))

    local plt
    for (k, y) in enumerate(yrs)
        colors = [get(vals, (m, y), NaN) for m in nums]
        ax = Axis(fig[cld(k, nc), mod1(k, nc)]; title = string(y), aspect = DataAspect())
        hidedecorations!(ax)
        plt = poly!(ax, m_shapefile[:, 1]; color = colors, colormap = cmap,
                    colorrange = crange, nan_color = :lightgray,
                    strokecolor = :black, strokewidth = 0.5)

        # stations with a value this year
        has = [haskey(svals, (i, y)) for i in sid]
        scatter!(ax, sx[has], sy[has];
                 color = [svals[(i, y)] for i in sid[has]],
                 colormap = cmap, colorrange = crange,
                 strokecolor = :black, strokewidth = 1, markersize = markersize)
    end
    Colorbar(fig[:, nc + 1], plt; label = string(param))
    Label(fig[0, 1:nc], "best config: $param"; fontsize = 18, font = :bold)
    return fig, pm
end 