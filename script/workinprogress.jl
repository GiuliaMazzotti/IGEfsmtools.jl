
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

id_pb = [73034002, 6016001, 73055001, 74056400, 5064001, 74085001, 26142001, 38442001, 73138002, 4136001, 38207001, 74034001, 74056005, 5064403, 4115001, 
        74173001, 5090002, 73197001, 5101001, 5101400, 38366001, 38395403, 6127001, 73261001,  73232001, 73301001, 74286400, 74290002, 5182001, 5183001]