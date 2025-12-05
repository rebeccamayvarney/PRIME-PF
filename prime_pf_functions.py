import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import json
import iris
from scipy.interpolate import interp1d
import glob
from matplotlib import cm as _cm

import jules_functions
import functions

scenario_names = {
    "ssp534_over": "SSP5-3.4 Over",
    "ssp585": "SSP5-8.5",
    "ssp126": "SSP1-2.6",
}


# ##############################################################################
def add_legend(ax):
    handles, labels = ax.get_legend_handles_labels()
    label_handle_pairs = list(zip(labels, handles))
    import re

    def extract_percentile(label):
        match = re.search(r"\d+", label)
        return int(match.group()) if match else float("inf")

    sorted_label_handle_pairs = sorted(
        label_handle_pairs, key=lambda x: extract_percentile(x[0])
    )
    sorted_labels, sorted_handles = zip(*sorted_label_handle_pairs)
    unique_labels = dict(zip(sorted_labels, sorted_handles))
    ax.legend(
        unique_labels.values(), unique_labels.keys(), loc="lower left", fontsize="small"
    )


# ##############################################################################
def _concat_cmap(cmap1, cmap2):
    """Make a new colormap by concatenating two colormaps."""
    cdict = {}

    cdict1 = cmap1._segmentdata.copy()
    cdict2 = cmap2._segmentdata.copy()
    if not callable(cdict1["red"]):
        for c in ["red", "green", "blue"]:
            cdict[c] = [(0.5 * p, c1, c2) for (p, c1, c2) in cdict1[c]]
    else:
        for c in ["red", "green", "blue"]:
            cdict[c] = []
        ps = np.linspace(0, 1, 10)
        colors = cmap1(ps)
        for p, (r, g, b, _) in zip(ps, colors):
            cdict["red"].append((0.5 * p, r, r))
            cdict["green"].append((0.5 * p, g, g))
            cdict["blue"].append((0.5 * p, b, b))
    if not callable(cdict2["red"]):
        for c in ["red", "green", "blue"]:
            cdict[c].extend([(0.5 * (1 + p), c1, c2) for (p, c1, c2) in cdict2[c]])
    else:
        ps = np.linspace(0, 1, 10)
        colors = cmap2(ps)
        for p, (r, g, b, _) in zip(ps, colors):
            cdict["red"].append((0.5 * (1 + p), r, r))
            cdict["green"].append((0.5 * (1 + p), g, g))
            cdict["blue"].append((0.5 * (1 + p), b, b))

    return LinearSegmentedColormap(
        "combined_cmap",
        cdict,
    )


def _fill_pigtailed_cmap(cdict, channel1, channel2):
    return [(0.5 * (1 - p), c1, c2) for (p, c1, c2) in reversed(cdict[channel1])] + [
        (0.5 * (1 + p), c1, c2) for (p, c1, c2) in cdict[channel2]
    ]


def _pigtailed_cmap(cmap, swap_order=("green", "red", "blue")):
    """Make a new colormap by concatenating a colormap with its reverse."""
    cdict = cmap._segmentdata.copy()

    return LinearSegmentedColormap(
        "pigtailed_cmap",
        {
            "green": _fill_pigtailed_cmap(cdict, swap_order[0], "green"),
            "blue": _fill_pigtailed_cmap(cdict, swap_order[1], "blue"),
            "red": _fill_pigtailed_cmap(cdict, swap_order[2], "red"),
        },
    )


# Define the cyan_copper colormap using the _pigtailed_cmap function
print(_concat_cmap(_cm.afmhot_r, _cm.bone))

print(_pigtailed_cmap(_cm.bone))
colormaps = {
    "cold_hot": _pigtailed_cmap(_cm.hot),
    "cyan_copper": _pigtailed_cmap(_cm.copper),
    "purple_green": _pigtailed_cmap(_cm.Greens_r, swap_order=("red", "blue", "green")),
    "twilight": _cm.twilight,
    "brown_blue": _pigtailed_cmap(_cm.bone),
    "hot_black_bone": _concat_cmap(_cm.afmhot_r, _cm.bone),
    # Add other colormaps here
}

scenario_colors = {
    "ssp585": "twilight",
    "ssp534_over": "twilight",
    "ssp126": "twilight",
}
# scenario_colors = {"ssp585": "cold_hot", "ssp534_over": "cyan_copper",
#                    "ssp126": "purple_green"}


# ##############################################################################
def make_ts_frac(pftfrac, pftname, pftidx, landfrac, make_ts=True):
    if isinstance(pftidx, list):
        pftidx_plus_one = [x + 1 for x in pftidx]
        constraint = iris.Constraint(
            vegtype=lambda cell: min(pftidx_plus_one) - 0.5
            < cell
            < max(pftidx_plus_one) + 0.5
        )
        cube_pft = pftfrac.extract(constraint)
        cube_pft = cube_pft.collapsed(["vegtype"], iris.analysis.SUM) / 100.0  # to frac
    else:
        cube_pft = (
            pftfrac.extract(iris.Constraint(vegtype=pftidx + 1)) / 100.0
        )  # to frac
    cube_pft.var_name = pftname
    if make_ts:
        cube_pft_ts = functions.global_total(
            cube_pft, landfrac=landfrac, units_out="1e6 km2"
        )
        return cube_pft_ts
    else:
        return cube_pft


# ##############################################################################
def read_co2_gmt(pwdco2temp, probval, scenario):
    filename = f"{pwdco2temp}{probval}_ssprcmip_{scenario}_co2_conc.dat"
    data_co2 = np.loadtxt(filename)
    year_coord = iris.coords.DimCoord(data_co2[:, 0], long_name="year", units="years")
    co2_cube = iris.cube.Cube(
        data_co2[:, 1],
        dim_coords_and_dims=[(year_coord, 0)],
        long_name="CO2 concentration",
        var_name="co2_mmr",
        units="",
    )  # Replace with appropriate units
    filename = f"{pwdco2temp}{probval}_ssprcmip_{scenario}_temp.dat"
    data_temp = np.loadtxt(filename)
    year_coord = iris.coords.DimCoord(data_temp[:, 0], long_name="year", units="years")
    gmt_cube = iris.cube.Cube(
        data_temp[:, 1],
        dim_coords_and_dims=[(year_coord, 0)],
        long_name="Global mean temperature",
        var_name="gmt",
        units="K",
    )  # Replace with appropriate units
    return co2_cube, gmt_cube


# ##############################################################################
def make_ts_cube(cube, name, landfrac):
    # for each timeseries check for data values which are very different from the
    # ones before or the ones after and flag and replace them with mean of ones
    # before and ones after. if it is the first or last value then replace it with
    # the next or previous value
    nan_indices = np.argwhere(np.isnan(cube.data))
    if nan_indices.size > 0:
        print(f"ERROR: NaN values found at indices: {nan_indices}")
    else:
        print("No NaN values found in the cube data.")
    try:
        cube.convert_units("kg/m2")
        cube_ts = functions.global_total(cube, landfrac=landfrac, units_out="Gt")
    except:
        try:
            cube.convert_units("kg/m2/year")
            cube_ts = functions.global_total(
                cube, landfrac=landfrac, units_out="Gt/year"
            )
        except:
            try:
                cube_ts = functions.global_total(cube, sumvals=False)
            except:
                print("ERROR: " + name + " cant make cube_ts")
                cube_ts = None
    return cube_ts


# ##############################################################################
def process_cube_data(pwdin, probval, scenario, mask, cube_name, endyear=None):
    """
    Process cube data based on the given parameters.

    Parameters:
    - pwdin: str, the input directory path
    - probval: str, the probability value
    - scenario: str, the scenario
    - mask: iris.cube.Cube, the mask to apply
    - landfrac: iris.cube.Cube, the land fraction

    Returns:
    -cube_ts: iris.cube.Cube, the processedcube time series
    """
    cube_filename = (
        f"{pwdin}/*{probval}*{scenario}*/*{probval}*{scenario}*{cube_name}_1*.nc"
    )
    if endyear is not None:
        cube_filename = f"{pwdin}/*{probval}*{scenario}*/*{probval}*{scenario}*{cube_name}_1*{endyear}.nc"

    print(cube_filename)
    cube_file = glob.glob(cube_filename)
    if len(cube_file) == 0:
        print(f"ERROR: File not found: {cube_filename}")
        return None
    elif len(cube_file) == 1:
        cube = iris.load_cube(cube_file)
        cube.coord("latitude").units = "degrees"
        cube.coord("longitude").units = "degrees"
        cube.coord("longitude").long_name = "longitude"
        cube.coord("longitude").circular = True
        # cube =cube.regrid(mask, iris.analysis.Nearest())
        cube.data = cube.data * mask.data
        cube = jules_functions.conv_360days_to_sec(cube)
        iris.coord_categorisation.add_year(cube, "time")
        iris.util.promote_aux_coord_to_dim_coord(cube, "year")
        # qplt.pcolormesh(cube[0][0])
        # plt.show()
    return cube


# ##############################################################################
def interp_data(cube, x_interp):
    year_coord = iris.coords.DimCoord(x_interp, long_name="year", units="years")
    # Initialize a list to store interpolated data for each realization_values
    interpolated_data = []
    # Loop through each realization_values
    if "realization" in [coord_var.name() for coord_var in cube.coords()]:
        for realization_values in range(cube.shape[0]):
            # Extract data for the current realization_values
            cubesel = cube[realization_values]
            # print(cubesel)
            interp_func = interp1d(
                cubesel.coord("year").points,
                cubesel.data,
                kind="linear",
                bounds_error=False,
                fill_value=(cubesel.data[0], cubesel.data[-1]),
            )
            cube_interp = interp_func(x_interp)
            # Append the interpolated data to the list
            interpolated_data.append(cube_interp)
            # Convert the list of interpolated data to a numpy array
        interpolated_data = np.array(interpolated_data)
        # Create a new cube with the interpolated data
        cube_interp_cube = iris.cube.Cube(
            interpolated_data,
            dim_coords_and_dims=[(cube.coord("realization"), 0), (year_coord, 1)],
            standard_name=cube.standard_name,
            long_name=cube.long_name,
            var_name=cube.var_name,
            units=cube.units,
        )
    else:
        interp_func = interp1d(
            cube.coord("year").points,
            cube.data,
            kind="linear",
            bounds_error=False,
            fill_value=(cube.data[0], cube.data[-1]),
        )
        cube_interp = interp_func(x_interp)
        cube_interp_cube = iris.cube.Cube(
            cube_interp,
            dim_coords_and_dims=[(year_coord, 1)],
            standard_name=cube.standard_name,
            long_name=cube.long_name,
            var_name=cube.var_name,
            units=cube.units,
        )
    return cube_interp_cube


# ##############################################################################
def plot_region(ax, data_ts, temp_ts, plot_ts, color, label, max_temp, name):
    plt.sca(ax)
    if plot_ts:
        year = data_ts.coord("year").points
        data_min = np.min(data_ts.data, axis=0)
        data_max = np.max(data_ts.data, axis=0)
        plt.fill_between(
            year, data_min, data_max, color=color, alpha=0.3, label=f"{label} range"
        )
    else:
        if temp_ts.data.shape == data_ts.data.shape:
            for realization in range(data_ts.shape[0]):
                # realization=0
                plt.plot(
                    temp_ts.data[realization, :],
                    data_ts.data[realization, :],
                    color=color,
                    label=label,
                )
        else:
            for realization in range(data_ts.shape[0]):
                # realization=0
                plt.plot(
                    temp_ts.data, data_ts.data[realization, :], color=color, label=label
                )
        # plt.xlim(0, max_temp)
        ax.set_xlabel("temp change")
    ax.set_title(name)
    ax.set_ylabel(name)


# ##############################################################################
def plot_data_series(
    ax,
    data_ts,
    temp_ts,
    plot_ts,
    color,
    label,
    max_temp,
    name,
    change=False,
    realization_values=[-1],
    linestyle="solid",
):
    if int(realization_values[0]) > 0:
        realization_values = realization_values
    else:
        realization_values = range(data_ts.shape[0])

    plt.sca(ax)
    if plot_ts:
        year = data_ts.coord("year").points
        for realization in realization_values:
            # realization=0
            if change:
                plt.plot(
                    year,
                    data_ts.data[realization, :] - data_ts.data[realization, :],
                    color=color,
                    label=label,
                )
            else:
                plt.plot(year, data_ts.data[realization, :], color=color, label=label)
    else:
        if temp_ts.data.shape == data_ts.data.shape:
            for realization in realization_values:
                # realization=0
                if change:
                    plt.plot(
                        temp_ts.data[realization, :] - temp_ts.data[realization, 0],
                        data_ts.data[realization, :] - data_ts.data[realization, 0],
                        color=color,
                        label=label,
                    )
                else:
                    plt.plot(
                        temp_ts.data[realization, :],
                        data_ts.data[realization, :],
                        color=color,
                        label=label,
                    )
        else:
            for realization in realization_values:
                # realization=0
                if change:
                    plt.plot(
                        temp_ts.data - temp_ts.data[0],
                        data_ts.data[realization, :] - data_ts.data[realization, 0],
                        color=color,
                        label=label,
                    )
                else:
                    plt.plot(
                        temp_ts.data,
                        data_ts.data[realization, :],
                        color=color,
                        label=label,
                        linestyle=linestyle,
                    )
        # plt.xlim(0, max_temp)
        ax.set_xlabel(temp_ts.var_name)
    ax.set_title(data_ts.var_name)
    ax.set_ylabel(data_ts.var_name)


# ##############################################################################
def make_colormap(colorscheme, percentiles):
    cmap = colormaps[colorscheme]
    # cmap = plt.get_cmap(colorscheme)
    percentiles = [float(p) for p in percentiles]
    percentiles = [0.0, 0.03, 0.1, 0.25, 0.5, 0.75, 0.9, 0.97, 1.0]
    start = 0.03
    stop = 0.97
    scaled_percentiles = start + np.array(percentiles) * (stop - start)
    # cropped_cmap = LinearSegmentedColormap.from_list(
    #      "custom_colormap", cmap(np.linspace(start, stop, 256))
    #  )
    cropped_cmap = LinearSegmentedColormap.from_list(
        "custom_colormap", cmap(scaled_percentiles)
    )

    num_colors = len(percentiles)
    # cropped_cmap=cmap
    colors = [cropped_cmap(i / (num_colors - 1)) for i in range(num_colors)]
    # mid = num_colors // 2
    # colors = colors[:mid][::-1] + colors[mid:][::-1]
    return colors


# ##############################################################################
def get_key_from_value(d, value):
    for key, val in d.items():
        if val == value:
            return key
    return None


# ##############################################################################
def load_fairdict():
    fair_dict_path = "data/fairssp_dict.json"
    with open(fair_dict_path) as f:
        fair_dict = json.load(f)
    return fair_dict


# ##############################################################################
def load_mask(region="reccap2"):
    mask = iris.load_cube("data/RECCAP2_tundra.nc")
    landfrac = iris.load_cube("data/landfrac_imogen.nc")
    mask = mask.regrid(landfrac, iris.analysis.Nearest())
    if region == "reccap2":
        mask.data[~mask.data.mask] = 1.0
    elif region == "tundra":
        mask.data.mask[mask.data == 0] = True
    elif region == "boreal":
        mask.data.mask[mask.data == 1] = True
        mask.data[~mask.data.mask] = 1.0
    elif region == "global":
        mask = iris.load_cube("data/icemask_imogen.nc")
        landfrac = iris.load_cube("data/landfrac_imogen.nc")
        mask = mask.regrid(landfrac, iris.analysis.Nearest())
    else:
        raise ValueError("Unknown region")
    # qplt.pcolormesh(mask)
    # plt.show()
    return mask, landfrac
