
# **************************************
# Plots scatter between obs and sim per sim categorized by "groups" selection
# Produces one plot per sim
function plot_scatter_run(df::DataFrame; config = nothing, simcol = :sim_max_own, fsize = (1100, 600))
    config === nothing || (df = filter(:config => ==(config), df))
    df = filter(r -> !isnan(r.obs_max) && !isnan(r[simcol]) && r[simcol] > 0, df)
    isempty(df) && error("No valid points")
    label = string(first(df.config))
    groups = unique(df.group)

    f = Figure(size = fsize)
    ax = Axis(f[1, 1]; xlabel = "Obs annual max HS [m]", ylabel = "Sim annual max HS [m]",
              title = label, aspect = 1)
    panel = GridLayout(f[1, 2]; tellheight = false, valign = :top)

    lim = max(maximum(df.obs_max), maximum(df[!, simcol]))
    for (g, gr) in enumerate(groups)
        sub = filter(:group => ==(gr), df)
        x, y = sub.obs_max, sub[!, simcol]
        color = Makie.wong_colors()[mod1(g, 7)]
        name = "$gr (n=$(length(x)), $(length(unique(sub.id))) st.)"
        scatter!(ax, x, y; color = color, markersize = 8, label = name)
        txt = "$name\nRMSE: $(round(rmse(y, x), digits = 3)) m, " *
              "Bias: $(round(bias(y, x), digits = 3)) m, R²: $(round(r2(y, x), digits = 3))"
        Label(panel[g, 1], txt; color = color, halign = :left, justification = :left, tellwidth = false)
    end
    lines!(ax, [0, lim], [0, lim]; color = :black, linestyle = :dash)
    limits!(ax, 0, lim * 1.05, 0, lim * 1.05)
    axislegend(ax; position = :rb)
    colsize!(f.layout, 2, Relative(0.4))
    return f
end

# **************************************
# Valeurs par défaut quand le paramètre n'est pas précisé dans la config
const PARAM_DEFAULTS = (bias = 100.0, z0 = 0.002, adm = 100.0, adc = 1000.0, amin = 0.6)

function parse_config(cfg)
    p = Dict(pairs(PARAM_DEFAULTS))
    for part in strip.(split(String(cfg), "|"))
        if (m = match(r"^bias(\d*\.?\d+)%$", part)) !== nothing
            p[:bias] = parse(Float64, m.captures[1])      # "bias105%" -> 105
        elseif part == "bias"
            p[:bias] = 100.0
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
    return (; p...)     # NamedTuple (bias, z0, adm, adc, amin)
end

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

function heatmap_params_grouped(metrics_path; param::Symbol = :bias, groupcol = :altitude,
                                bands = nothing, cmap = :viridis, rank = nothing)
    df = CSV.read(metrics_path, DataFrame)
    rank === nothing || (df = filter(:rank => ==(rank), df))
    df = dropmissing(df, groupcol)

    df.val = [getproperty(parse_config(c), param) for c in df.config]
    df = filter(r -> !isnan(r.val), df)
    isempty(df) && error("Paramètre $param introuvable dans les configs")

    # groupe : valeur brute (massif), ou bande d'altitude si `bands` est donné
    # ex. bands = [0, 1000, 1500, 2000, 2500, 3500]
    if bands === nothing
        df.grp = df[!, groupcol]
    else
        df.grp = [searchsortedlast(bands, a) for a in df[!, groupcol]]
        df = filter(r -> 1 <= r.grp < length(bands), df)
    end

    glabel(g) = bands === nothing ? "$groupcol $g" : "$(bands[g])–$(bands[g+1]) m"

    agg = combine(groupby(df, [:id, :year, :grp]), :val => mean => :val)

    gs  = sort(unique(agg.grp))
        yrs = sort(unique(agg.year))

    # ids ordonnés par groupe pour que les groupes restent contigus
        ids, counts = Int[], Int[]
    for g in gs
        ids_g = sort(unique(agg.id[agg.grp .== g]))
        append!(ids, ids_g)
        push!(counts, length(ids_g))
    end
    iidx = Dict(i => k for (k, i) in enumerate(ids))
    yidx = Dict(y => k for (k, y) in enumerate(yrs))

    Z = fill(NaN, length(ids), length(yrs))
    for r in eachrow(agg)
        Z[iidx[r.id], yidx[r.year]] = r.val
    end

    fig = Figure(size = (max(900, 30 * length(ids)) + 80, 620))
        ax = Axis(fig[1, 1]; xlabel = "id", ylabel = "year", title = "best config: $param",
                xticks = (eachindex(ids), string.(ids)),
                yticks = (eachindex(yrs), string.(yrs)),
                            xticklabelrotation = π/4)
    hm = heatmap!(ax, Z; colormap = cmap, nan_color = :lightgray)

    # séparateurs et étiquettes de groupe
    edge = 0.5
    for (k, g) in enumerate(gs)
        n = counts[k]
        edge += n
        k < length(gs) && vlines!(ax, edge; color = :black, linewidth = 2)
        text!(ax, edge - n/2, length(yrs) + 0.8; text = "$(glabel(g)) (n=$n)",
                align = (:center, :bottom), fontsize = 12)
    end

    Colorbar(fig[1, 2], hm; label = string(param))
        return fig
end

function heatmap_params_grouped(metrics_path; param::Symbol = :bias, groupcol = :altitude,
                                bands = nothing, cmap = :viridis, rank = nothing, agg = mean,
                                mean_height = 2)          # hauteur de la ligne moyenne, en lignes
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
            text = "$(glabel(g)) (n=$n)",
            align = (:center, :bottom), fontsize = 12)
    end
    ylims!(ax, 0.5, y1 + 2.5)      # laisse la place pour les deux lignes de texte

    Colorbar(fig[1, 2], hm; label = string(param))
    return fig
end

function heatmap_params_grouped_mean(metrics_path; param::Symbol = :bias, groupcol = :altitude,
                                     bands = nothing, cmap = :viridis, rank = nothing, agg = mean)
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

    # one value per station: aggregated over all years
    agg_df = combine(groupby(df, [:id, :grp]), :val => agg => :val, :year => length => :nyears)

    gs = sort(unique(agg_df.grp))

    # stations ordered by group, and by value inside each group
    ids, counts = Int[], Int[]
    for g in gs
        sub = sort(agg_df[agg_df.grp .== g, :], :val)
        append!(ids, sub.id)
        push!(counts, nrow(sub))
    end
    iidx = Dict(i => k for (k, i) in enumerate(ids))

    Z = fill(NaN, length(ids), 1)
    for r in eachrow(agg_df)
        Z[iidx[r.id], 1] = r.val
    end

    fig = Figure(size = (max(900, 30 * length(ids)) + 80, 320))
    ax = Axis(fig[1, 1]; xlabel = "station id", title = "best config, mean over time: $param",
              xticks = (eachindex(ids), string.(ids)), yticksvisible = false,
              yticklabelsvisible = false, xticklabelrotation = π/4)
    hm = heatmap!(ax, Z; colormap = cmap, nan_color = :lightgray)

    edge = 0.5
    for (k, g) in enumerate(gs)
        n = counts[k]
        edge += n
        k < length(gs) && vlines!(ax, edge; color = :black, linewidth = 2)
        text!(ax, edge - n/2, 1.6; text = "$(glabel(g)) (n=$n)",
              align = (:center, :bottom), fontsize = 12)
    end

    Colorbar(fig[1, 2], hm; label = string(param))
    return fig
end

function map_params(metrics_path, m_shapefile; param::Symbol = :bias, agg = mean,
                    rank = nothing, years = nothing, cmap = :viridis)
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

    # une couleur par polygone, NaN si le massif n'a pas de donnée
    nums   = Int.(m_shapefile.massif_num)
    colors = [get(vals, m, NaN) for m in nums]

    fig = Figure(size = (900, 700))
    ax  = Axis(fig[1, 1]; title = "best config: $param", aspect = DataAspect())
    plt = poly!(ax, m_shapefile[:, 1]; color = colors, colormap = cmap,
                nan_color = :lightgray, strokecolor = :black, strokewidth = 0.5)
    Colorbar(fig[1, 2], plt; label = string(param))
    return fig, per_massif
end

function map_params_years(metrics_path, m_shapefile, s_shapefile; param::Symbol = :bias, agg = mean, rank = nothing, years = nothing, 
                              ncols = 7, panel = (350, 500), cmap = :viridis, colorrange = nothing, markersize = 8)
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