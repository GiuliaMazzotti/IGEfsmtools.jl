include("data_management.jl")

# *************************************************************************
# Loading sims
# *************************************************************************
sim = load_sim(sim_file_path)
sims = load_sims_dir(sim_dir_path)

# *************************************************************************
# Metrics files
# *************************************************************************
# **** Max hs metrics (precip bias factor) ****
# Only for raw sim
# possible not to overwrite the file
all_factors = max_hs_factors_runs(obs, sims; groups=groups)
CSV.write(settings_path["hs_metrics"], all_factors)

# **** Best config metrics ****
best_sims = best_sims_per_station_per_year(settings_path["metrics_years"], sims)
CSV.write(settings_path["best_metrics"], best_sims[2])

# *************************************************************************
# Time series
# *************************************************************************
# **** Bands plot ****
# On a single fig, plots one graph per group 
fig = plot_runs(obs, sims; groups = groups)
# save(settings_path["plot"]*"snowdepth_band.png", fig)

# **** Scatter plots ****
# figs = [label => plot_scatter_run(mtrcs) for (label, mtrcs) in all_groups_metrics]
# for (label, f) in figs
#     save(settings_path["plot"]*"max_scatter_$(replace(label, r"[^\w.\-]+" => "_")).png", f)
# end

# **** Single station plots ****
ids = sort(collect(skipmissing(settings["INIT"]["list_id"])))
for id in ids
    f = plot_runs(obs, sims; groups = station_groups([id], names_of), fsize = (1200, 500))
    save(settings_path["plot"]*"snowdepth_calib_station_$(id).png", f)
end

# **** Single group plots ****
for grp in groups
    f = plot_runs(obs, sims; groups = [grp], fsize = (1200, 500))
    save(settings_path["plot"]*"snowdepth_calib_group_$(grp[1]).png", f)
end

# **** Year group plots ****
period = (DateTime(2018,8,1), DateTime(2023,7,31))
figs = plot_year_runs(obs, sims; groups, period = period, fsize = (1400, 600))
for (label, f) in figs
    save(settings_path["plot"]*"/time_series/snowdepth_$(replace(label, r"[^A-Za-z0-9]+" => "_"))_$(year(period[1]))-$(year(period[2])).png", f)
end

# *************************************************************************
# Box plots
# *************************************************************************
boxplot = boxplot_metric(settings_path["metrics"]; col = :bias, groups = groups)
save(settings_path["plot"]*"bias_boxplot.png", boxplot)

#*********************
heatmap = heatmap_metrics(settings_path["hs_metrics"]; col = :bias)
save(settings_path["plot"]*"bias_heatmap.png", heatmap) 


# *************************************************************************
# Other plots
# *************************************************************************
# **** Crocus ****
# save(settings_path["group_bands"], plot_runs(obs, sims, cro; groups = groups))


# *************************************************************************
# Ensemble plots
# *************************************************************************
sims_by_station, ranking_metrics = best_sims_per_station_per_year(settings_path["metrics"], sim_dir; n = 10)

# for (id, y) in sort(collect(keys(sims_by_station)))
#     g = station_groups([id], names_of)
#     figs = plot_year_runs(obs, sims_by_station[id, y]; groups = g, period = period, fsize = (1400, 700))
#     for (title, f) in figs
#         name = replace(title, r"[^A-Za-z0-9]+" => "_")
#         save(settings_path["plot"] * "_$(name)_$(year(period[1]))-$(year(period[2])).png", f)
#     end
# end 

#*********************
ids = sort(collect(skipmissing(settings["INIT"]["list_id"])))

# plots heatmap of all configurations by station averaged over time
for id in ids
    g = station_groups([id], names_of)
    fig = heatmap_metrics_ensemble(settings_path["metrics"]; col = :bias, groups = g, ncols = 3)
    name = replace(first(g)[1], r"[^A-Za-z0-9]+" => "_")
    save(settings_path["plot"] * "heatmap_bias_$(name).png", fig)
end

years = [2010,2011,2012,2013,2014,2015,2016,2017,2018,2019,2020,2021,2022,2023]

# plots heatmap of all configurations by station by year
for id in ids
    g = station_groups([id], names_of)
    name = replace(first(g)[1], r"[^A-Za-z0-9]+" => "_")
    for y in years
        try
            fig = heatmap_metrics_ensemble(path_year; col = :bias, groups = g, years = [y], ncols = 3)
            save(settings_path["plot"] * "heatmap_bias_$(name)_$(y).png", fig)
        catch e
            @warn "skip $id $y" e
        end
    end
end

#*********************
heatmap_grouped(metrics_path; groupcol = :altitude, col = :bias)

#*********************
heatmap = heatmap_metaanalysis(settings_path["hs_metrics"]; col=:factor_date)
save(settings_path["plot"]*"heatmap_factor_date.png", heatmap) 