import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import iris.plot as iplt
import iris
import numpy as np
import sys
import matplotlib.colors as mcolors
import iris.quickplot as qplt

import jules_functions
# import functions

from prime_pf_functions import load_mask
from prime_pf_functions import (
    make_colormap,
    get_key_from_value,
    plot_data_series,
    load_fairdict,
    scenario_colors,
    plot_region,
)

mask, landfrac = load_mask()
pwdin = "data/"
runidall = ["pfch4"]
runid = "pfch4"

probdis = ["1251", "1015", "1294", "1523", "1469", "2236", "1669", "2037", "431"]
fair_dict = load_fairdict()
percentiles = [
    get_key_from_value(fair_dict["ssprcmip_ssp585"], value) for value in probdis
]


def template_ax():
    fig, ax = plt.subplots(subplot_kw={"projection": ccrs.NorthPolarStereo()})
    crs_latlon = ccrs.PlateCarree()
    ax.coastlines(linewidth=1.0, color="black")
    ax.set_extent((-180.0, 180.0, 50.0, 90.0), crs=crs_latlon)
    ax.add_feature(cfeature.OCEAN, facecolor="lightcyan")
    ax.add_feature(cfeature.LAND, facecolor="white")
    return fig, ax


def template_ax_triple():
    fig, axs = plt.subplots(
        ncols=3, figsize=(15, 5), subplot_kw={"projection": ccrs.NorthPolarStereo()}
    )
    crs_latlon = ccrs.PlateCarree()
    for ax in axs:
        ax.coastlines(linewidth=1.0, color="black")
        ax.set_extent((-180.0, 180.0, 50.0, 90.0), crs=crs_latlon)
        ax.add_feature(cfeature.OCEAN, facecolor="lightcyan")
        ax.add_feature(cfeature.LAND, facecolor="white")
    return fig, axs


def template_ax_two_by():
    fig, axs = plt.subplots(
        ncols=2,
        nrows=2,
        figsize=(10, 10),
        subplot_kw={"projection": ccrs.NorthPolarStereo()},
    )
    crs_latlon = ccrs.PlateCarree()
    for ax in axs.flatten():
        ax.coastlines(linewidth=1.0, color="black")
        ax.set_extent((-180.0, 180.0, 50.0, 90.0), crs=crs_latlon)
        ax.add_feature(cfeature.OCEAN, facecolor="lightcyan")
        ax.add_feature(cfeature.LAND, facecolor="white")
    return fig, axs


def template_ax_eval_main():
    fig, axs = plt.subplots(
        ncols=2,
        nrows=1,
        figsize=(10, 5),
        subplot_kw={"projection": ccrs.NorthPolarStereo()},
    )
    crs_latlon = ccrs.PlateCarree()
    for ax in axs.flatten():
        ax.coastlines(linewidth=1.0, color="black")
        ax.set_extent((-180.0, 180.0, 50.0, 90.0), crs=crs_latlon)
        ax.add_feature(cfeature.OCEAN, facecolor="lightcyan")
        ax.add_feature(cfeature.LAND, facecolor="white")
    return fig, axs


def template_ax_eval_QC():
    fig, axs = plt.subplots(
        ncols=2,
        nrows=3,
        figsize=(10, 15),
        subplot_kw={"projection": ccrs.NorthPolarStereo()},
    )
    crs_latlon = ccrs.PlateCarree()
    for ax in axs.flatten():
        ax.coastlines(linewidth=1.0, color="black")
        ax.set_extent((-180.0, 180.0, 50.0, 90.0), crs=crs_latlon)
        ax.add_feature(cfeature.OCEAN, facecolor="lightcyan")
        ax.add_feature(cfeature.LAND, facecolor="white")
    return fig, axs


def template_ax_eval_supp():
    fig, axs = plt.subplots(
        ncols=2,
        nrows=3,
        figsize=(10, 15),
        subplot_kw={"projection": ccrs.NorthPolarStereo()},
    )
    crs_latlon = ccrs.PlateCarree()
    for ax in axs.flatten():
        ax.coastlines(linewidth=1.0, color="black")
        ax.set_extent((-180.0, 180.0, 50.0, 90.0), crs=crs_latlon)
        ax.add_feature(cfeature.OCEAN, facecolor="lightcyan")
        ax.add_feature(cfeature.LAND, facecolor="white")
    return fig, axs


def template_ax_twelve():
    fig, axs = plt.subplots(
        ncols=4,
        nrows=4,
        figsize=(6, 5),
        subplot_kw={"projection": ccrs.NorthPolarStereo()},
    )
    crs_latlon = ccrs.PlateCarree()
    for ax in axs[0:3, :].flatten():
        ax.coastlines(linewidth=0.5, color="black")
        ax.set_extent((-180.0, 180.0, 50.0, 90.0), crs=crs_latlon)
        ax.add_feature(cfeature.OCEAN, facecolor="lightcyan")
        ax.add_feature(cfeature.LAND, facecolor="white")
    for ax in axs[3, :]:
        ax.remove()
    cbar_one = fig.add_subplot(4, 4, 14, aspect=12)
    cbar_two = fig.add_subplot(4, 4, 16, aspect=12)
    return fig, axs, cbar_one, cbar_two


def get_perc_from_ID(ID):
    perc = get_key_from_value(fair_dict["ssprcmip_ssp585"], ID)
    return perc


def calc_total_for_anno(cube):
    total = np.sum(cube.data)
    return total


def calc_total(cube):
    weights = iris.analysis.cartography.area_weights(cube)
    cube_sum = cube.collapsed(
        ["latitude", "longitude"], iris.analysis.SUM, weights=weights
    )
    if (
        cube_sum.var_name == "npp"
        or cube_sum.var_name == "nep"
        or cube_sum.var_name == "rh"
        or cube_sum.var_name == "fFireAll"
    ):
        cube_sum.convert_units("Gt/m2/year")
        cube_sum.units = "Gt C/year"
    elif cube_sum.var_name == "cSoil" or cube_sum.var_name == "cVeg":
        cube_sum.convert_units("Gt/m2")
        cube_sum.units = "Gt C"
    return cube_sum


def process_data(var, scenario, prob, runid, year):
    if runid == "pfch4":
        end_year = "2310"
    elif runid == "pfch4_fixedveg":
        end_year = "2310"
    elif runid == "pfch4fire":
        end_year = "2310"
    elif runid == "es_ssp":
        end_year = "2490"
    if runid == "es_ssp":
        runid_filename = "es"
    else:
        runid_filename = runid

    if var == "rh":
        var_string = var
    #     var_string = "rh_1"
    # elif var == "cSoil":
    #     var_string = "cSoil_1"
    else:
        var_string = var
    filein = (
        pwdin
        + scenario
        + f"/{runid_filename}_{prob}_{scenario}_{var_string}_1850_{end_year}.nc"
    )

    cube = iris.load_cube(filein)
    cube.coord("latitude").units = "degrees"
    cube.coord("longitude").units = "degrees"
    cube.coord("longitude").long_name = "longitude"
    cube.coord("longitude").circular = True
    cube.data = cube.data * mask.data
    cube = jules_functions.conv_360days_to_sec(cube)
    if var == "rh" or var == "npp" or var == "rh_label" or var == "nep":
        cube.convert_units("g/m2/year")
    iris.coord_categorisation.add_year(cube, "time")
    iris.util.promote_aux_coord_to_dim_coord(cube, "year")
    year_cons = iris.Constraint(year=year)
    cube = cube.extract(year_cons)
    cube_ensmean = cube.collapsed("realization", iris.analysis.MEAN)

    # Function to determine if all signs are the same
    def all_same_sign(data):
        signs = np.sign(data)
        return np.all(signs == signs[0], axis=0)

    # Get the data from the cube
    same_sign = all_same_sign(cube.data)
    new_data = np.where(same_sign, 1, -1)
    new_data = np.ma.masked_array(new_data, mask=cube_ensmean.data.mask)
    cube_sign = iris.cube.Cube(
        new_data,
        long_name="same_sign_indicator",
        dim_coords_and_dims=[
            (cube.coord("latitude"), 0),
            (cube.coord("longitude"), 1),
        ],
    )
    return cube_ensmean, cube_sign


# def calc_cum_nep(t1, t2, scenario, prob, runid):


# npp_levels = np.linspace(0, 1200, 11)
# max_val = 0.04 * 1000
# min_val = -0.04 * 1000
# levels = np.linspace(min_val, max_val, 11)


def plot_data(c1, ax, config, viz_type="contourf", cbar=False):
    levels = np.linspace(config["levels"][0], config["levels"][1], 9)
    cmap = config["cmap"]
    if viz_type == "contourf":
        viz = ax.contourf(
            c1.coord("longitude").points,
            c1.coord("latitude").points,
            c1.data,
            cmap=cmap,
            levels=levels,
            transform=ccrs.PlateCarree(),
            extend="both",
        )
    elif viz_type == "pcolormesh":
        viz = ax.pcolormesh(
            c1.coord("longitude").points,
            c1.coord("latitude").points,
            c1.data,
            cmap=cmap,
            vmin=config["levels"][0],
            vmax=config["levels"][1],
            transform=ccrs.PlateCarree(),
            axes=ax,
        )
    if cbar and config["cbar_style"] == "short":
        colorbar = plt.colorbar(viz, orientation="horizontal", shrink=0.8, pad=0.05)
    # elif cbar and config["cbar_style"] == "long":
    #     colorbar = fig.colorbar(
    #         viz,
    #         orientation="horizontal",
    #         shrink=2,
    #         aspect=40,
    #     )
    else:
        colorbar = None
    return viz, colorbar


def add_cbar_ax(contourf, label):
    cbar = plt.colorbar(
        contourf, orientation="vertical", location="right", label=label, shrink=0.5
    )


def add_big_cbar_ax(contourf, label):
    cbar = plt.colorbar(
        contourf, orientation="horizontal", location="bottom", label=label, shrink=1
    )


def annotate_total(ax, cube, unit):
    total = calc_total_for_anno(cube)
    if cube.units == "Gt/yr":
        ax.annotate(
            f"{total:.2f} {unit}",
            xy=(0.02, 0.02),
            ha="left",
            va="bottom",
            xycoords="axes fraction",
            fontsize=6,
        )
    elif cube.units == "Gt":
        ax.annotate(
            f"{total:.0f} {unit}",
            xy=(0.02, 0.02),
            ha="left",
            va="bottom",
            xycoords="axes fraction",
            fontsize=6,
        )


def title_ax(ax, scenario, prob, runid, year):
    year_configs = {
        2005: {"label": "2000-2010"},
        2095: {"label": "2090-2100"},
        2295: {"label": "2290-2300"},
    }
    if len(prob) < 5:
        perc = get_perc_from_ID(prob)
    else:
        perc = prob
    ax.set_title(
        f"{runid}, {scenario} {year_configs[year]['label']} ({float(perc) * 100} pth)",
        x=0.9,
        y=0.9,
    )


def time_delta_plot(
    var,
    t1,
    t2,
    scenario,
    percentile,
    runid,
    var_config,
    viz_type="contourf",
    save=False,
    show=False,
):
    fig, axs = template_ax_triple()
    c1_t1, c2_t1 = process_data(var, scenario, percentile, runid, t1)
    c1_t2, c2_t2 = process_data(var, scenario, percentile, runid, t2)
    delta = c1_t2 - c1_t1
    delta.var_name = var
    delta.units = c1_t1.units
    contourf_t1 = plot_data(c1_t1, axs[0], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_t1, label=f"{var} ({c1_t1.units})")
    title_ax(axs[0], scenario, percentile, runid, t1)
    annotate_total(axs[0], c1_t1)
    contourf_t2 = plot_data(c1_t2, axs[1], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_t2, label=f"{var} ({c1_t1.units})")
    title_ax(axs[1], scenario, percentile, runid, t2)
    annotate_total(axs[1], c1_t2)
    contourf_d = plot_data(delta, axs[2], config=var_config["delta"], viz_type=viz_type)
    add_cbar_ax(contourf_d, label=f"Change in {var} ({c1_t1.units})")
    title_ax(axs[2], scenario, percentile, runid, f"{t2} - {t1}")
    annotate_total(axs[2], delta)
    if show:
        plt.show()
    if save:
        save_dir = "./figs_2805"
        fig.savefig(
            f"{save_dir}/{var}_{scenario}_{percentile}_{runid}_timedelta_{t2}-{t1}.png"
        )


def time_triple_plot(
    var,
    t1,
    t2,
    t3,
    scenario,
    percentile,
    runid,
    var_config,
    viz_type="contourf",
    save=False,
    show=False,
):
    fig, axs = template_ax_triple()
    c1_t1, c2_t1 = process_data(var, scenario, percentile, runid, t1)
    c1_t2, c2_t2 = process_data(var, scenario, percentile, runid, t2)
    c1_t3, c2_t3 = process_data(var, scenario, percentile, runid, t3)
    contourf_t1 = plot_data(c1_t1, axs[0], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_t1, label=f"{var} ({c1_t1.units})")
    title_ax(axs[0], scenario, percentile, runid, t1)
    annotate_total(axs[0], c1_t1)
    contourf_t2 = plot_data(c1_t2, axs[1], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_t2, label=f"{var} ({c1_t1.units})")
    title_ax(axs[1], scenario, percentile, runid, t2)
    annotate_total(axs[1], c1_t2)
    contourf_t3 = plot_data(c1_t3, axs[2], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_t3, label=f"{var} ({c1_t1.units})")
    title_ax(axs[2], scenario, percentile, runid, f"{t3}")
    annotate_total(axs[2], c1_t3)
    if show:
        plt.show()
    if save:
        save_dir = "./figs_2805"
        fig.savefig(
            f"{save_dir}/{var}_{scenario}_{percentile}_{runid}_timetriple_{t1}_{t2}_{t3}.png"
        )


def scen_comp_plot(
    var,
    scen_1,
    scen_2,
    t1,
    percentile,
    runid,
    var_config,
    viz_type="contourf",
    save=False,
    show=False,
):
    fig, axs = template_ax_triple()
    c1_s1, c2_s1 = process_data(var, scen_1, percentile, runid, t1)
    contourf_1 = plot_data(c1_s1, axs[0], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_1, label=f"{var} ({c1_s1.units})")
    title_ax(axs[0], scen_1, percentile, runid, t1)
    annotate_total(axs[0], c1_s1)
    c1_s2, c2_s2 = process_data(var, scen_2, percentile, runid, t1)
    contourf_2 = plot_data(c1_s2, axs[1], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_2, label=f"{var} ({c1_s2.units})")
    title_ax(axs[1], scen_2, percentile, runid, t1)
    annotate_total(axs[1], c1_s2)
    delta = c1_s2 - c1_s1
    delta.var_name = var
    delta.units = c1_s2.units
    contourf_d = plot_data(delta, axs[2], config=var_config["delta"], viz_type=viz_type)
    add_cbar_ax(contourf_d, label=f"Change in {var} ({c1_s2.units})")
    title_ax(axs[2], f"{scen_2} - {scen_1}", percentile, runid, t1)
    annotate_total(axs[2], delta)
    if show:
        plt.show()
    if save:
        save_dir = "./figs_2805/scencomps"
        fig.savefig(
            f"{save_dir}/{var}_{scen_1}_{scen_2}_{percentile}_{runid}_scendelta_{t1}.png"
        )


def percentile_comp_plot(
    var,
    scen,
    t1,
    p1,
    p2,
    runid,
    var_config,
    viz_type="contourf",
    save=False,
    show=False,
):
    fig, axs = template_ax_triple()
    c1_p1, c2_p1 = process_data(var, scen, p1, runid, t1)
    contourf_1 = plot_data(c1_p1, axs[0], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_1, label=f"{var} ({c1_p1.units})")
    title_ax(axs[0], scen, p1, runid, t1)
    annotate_total(axs[0], c1_p1)
    c1_p2, c2_p2 = process_data(var, scen, p2, runid, t1)
    contourf_2 = plot_data(c1_p2, axs[1], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_2, label=f"{var} ({c1_p2.units})")
    title_ax(axs[1], scen, p2, runid, t1)
    annotate_total(axs[1], c1_p2)
    delta = c1_p2 - c1_p1
    delta.var_name = var
    delta.units = c1_p2.units
    contourf_d = plot_data(delta, axs[2], config=var_config["delta"], viz_type=viz_type)
    add_cbar_ax(contourf_d, label=f"Change in {var} ({c1_p2.units})")
    title_ax(
        axs[2], scen, f"{get_perc_from_ID(p2)} - {get_perc_from_ID(p1)}", runid, t1
    )
    annotate_total(axs[2], delta)
    if show:
        plt.show()
    if save:
        save_dir = "./figs_2805/percentilecomps"
        fig.savefig(
            f"{save_dir}/{var}_{scen}_{p1}_{p2}_{runid}_percentiledelta_{t1}.png"
        )


def jules_comp_plot(
    var,
    scen,
    percentile,
    t1,
    runid_1,
    runid_2,
    var_config,
    viz_type="contourf",
    save=False,
    show=False,
):
    fig, ax = template_ax_triple()
    c1_j1, c2_j1 = process_data(var, scen, percentile, runid_1, t1)
    contourf_1 = plot_data(c1_j1, ax[0], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_1, label=f"{var} ({c1_j1.units})")
    title_ax(ax[0], scen, percentile, runid_1, t1)
    annotate_total(ax[0], c1_j1)
    c1_j2, c2_j2 = process_data(var, scen, percentile, runid_2, t1)
    contourf_2 = plot_data(c1_j2, ax[1], config=var_config["abs"], viz_type=viz_type)
    add_cbar_ax(contourf_2, label=f"{var} ({c1_j2.units})")
    title_ax(ax[1], scen, percentile, runid_2, t1)
    annotate_total(ax[1], c1_j2)
    delta = c1_j2 - c1_j1
    delta.var_name = var
    delta.units = c1_j2.units
    contourf_d = plot_data(delta, ax[2], config=var_config["delta"], viz_type=viz_type)
    add_cbar_ax(contourf_d, label=f"Change in {var} ({c1_j2.units})")
    title_ax(ax[2], scen, percentile, f"{runid_2} - {runid_1}", t1)
    annotate_total(ax[2], delta)
    if show:
        plt.show()
    if save:
        save_dir = "./figs_2805/julescomps"
        fig.savefig(
            f"{save_dir}/{var}_{scen}_{percentile}_{runid_1}_{runid_2}_julesdelta_{t1}.png"
        )
