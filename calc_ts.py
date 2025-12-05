"""
Script to calculate regional timeseries.
"""

import sys
import iris
import numpy as np

from jules_functions import define_types
from prime_pf_functions import (
    read_co2_gmt,
    get_key_from_value,
    interp_data,
    load_fairdict,
    load_mask,
    process_cube_data,
    make_ts_frac,
    make_ts_cube,
)


region = "reccap2"  # "reccap2" or "tundra" or "boreal"
endyear = 2310
runidall = ["pfch4", "pfch4fire", "pfch4_fixedveg", "es_ssp"]

pwdbase = "data/"

variables = [
    "cSoil",
    "cVeg",
    "tas",
    "nep",
    "npp",
    "rh",
    "fFireAll",
    # "fSoilFire",
    # "fVegFire",
    # "cSoil_label",
    # "rh_label"
]

pwdco2temp = "/data/"
scenarios = ["ssp585", "ssp126", "ssp534_over", "ssp245"]

probdis = ["1015", "1251", "1294", "1523", "1469", "1669", "2037", "2236", "431"]
fair_dict = load_fairdict()
percentiles = [
    get_key_from_value(fair_dict["ssprcmip_ssp585"], value) for value in probdis
]

NO_LAND_TYPES = 17
veg_dict, grasses, trees, shrubs, bare, npft = define_types(NO_LAND_TYPES)
veg_types = ["trees", "grass", "shrubs", "bare"]

mask, landfrac = load_mask()


# ##############################################################################
def calculate_threshold(timeseries, factor=2):
    return np.std(timeseries) * factor


# ##############################################################################
def clean_timeseries(timeseries, threshold=None):
    if threshold is None:
        threshold = calculate_threshold(timeseries)
    cleaned_ts = timeseries.copy()
    for i in range(1, len(timeseries) - 1):
        # print(i,timeseries[i],timeseries[i-1])
        if (
            abs(timeseries[i] - timeseries[i - 1]) > threshold
            and abs(timeseries[i] - timeseries[i + 1]) > threshold
        ):
            cleaned_ts[i] = (timeseries[i - 1] + timeseries[i + 1]) / 2
            print(i, " value:", timeseries[i], timeseries[i - 1], timeseries[i + 1])
    if abs(timeseries[0] - timeseries[1]) > threshold:
        cleaned_ts[0] = timeseries[1]
        print("first value:", timeseries[0], timeseries[1])
    if abs(timeseries[-1] - timeseries[-2]) > threshold:
        cleaned_ts[-1] = timeseries[-2]
        print("last value:", timeseries[-1], timeseries[-2])
    return cleaned_ts


# main program ############################
mask, landfrac = load_mask(region=region)
for runid in runidall:
    data_dict = {}
    pwdin = pwdbase + runid
    print("pwdin", pwdin)
    for i, scenario in enumerate(scenarios):
        for j, probval in enumerate(probdis):
            co2_cube, gmt_cube = read_co2_gmt(pwdco2temp, probval, scenario)
            # print(gmt_cube)
            # make stock/flux/physics timeseries
            cubelist = []
            for key in variables:
                data = process_cube_data(
                    pwdin, probval, scenario, mask, key, endyear=endyear
                )
                print(data)
                if data is not None:
                    data = make_ts_cube(data, key, landfrac)
                    print(data)
                    if key == "npp":
                        indices = np.where(data.data < 0.0)
                        for index in zip(*indices):
                            if index[0] > 0:  # Ensure there is a previous value
                                data.data[index] = data.data[index[0] - 1, *index[1:]]
                    print(data)
                    print(data.coords())
                    print(gmt_cube)
                    data = interp_data(data, gmt_cube.coord("year").points)
                    cubelist.append(data)

            # make pft timeseries
            if runid != "pfch4_fixedveg":
                pft_frac = process_cube_data(
                    pwdin, probval, scenario, mask, "pft_frac", endyear=endyear
                )
                categories = [
                    ("trees", trees),
                    ("grasses", grasses),
                    ("shrubs", shrubs),
                    ("bare", bare),
                ]
                for category, data in categories:
                    data = make_ts_frac(pft_frac, category, data, landfrac)
                    cubelist.append(interp_data(data, gmt_cube.coord("year").points))

            # make nep and cumulative nep
            if "fFireAll" in [cube.var_name for cube in cubelist]:
                npp_ts, resp_ts, ffire_ts = (
                    cubelist[variables.index("npp")],
                    cubelist[variables.index("rh")],
                    cubelist[variables.index("fFireAll")],
                )
                print(npp_ts.var_name)
                nep = npp_ts - resp_ts - ffire_ts
                nep.long_name = "NPP-resp-fire"
                nep.var_name = "nep"
            else:
                npp_ts, resp_ts = (
                    cubelist[variables.index("npp")],
                    cubelist[variables.index("rh")],
                )
                if npp_ts.var_name != "npp":
                    raise
                if resp_ts.var_name != "rh":
                    raise
                nep = npp_ts - resp_ts
                nep.var_name = "nep"
                nep.long_name = "NPP-resp"
            cubelist.append(nep)

            cumulative_nep_data = np.nancumsum(nep.data, axis=1)
            # Create a new cube with the cumulative sum data
            cumulative_nep = iris.cube.Cube(
                cumulative_nep_data,
                long_name="cumulative_nep",
                units=nep.units,
                dim_coords_and_dims=[
                    (coord, dim) for coord, dim in zip(nep.coords(), range(nep.ndim))
                ],
            )
            cubelist.append(cumulative_nep)

            cubelist.append(gmt_cube)
            cubelist.append(co2_cube)

            # Store data in the dictionary
            percentile = get_key_from_value(fair_dict["ssprcmip_ssp585"], probval)
            iris.save(
                cubelist,
                "output/"
                + runid
                + "_"
                + region
                + "_"
                + percentile
                + "_"
                + scenario
                + ".nc",
            )
            # raise
