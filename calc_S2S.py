"""
This is a script to calculate the year and GMT of the
source to sink transition for each jules/scenario/ensemble realization.
"""

import iris
import xarray as xr
from functions import region, year_constraint

scenarios = ["ssp585", "ssp534_over", "ssp126", "ssp245"]
percentiles = ["1.0", "0.99", "0.95", "0.75", "0.5", "0.25", "0.05", "0.01", "0.0"]
runidall = ["pfch4", "pfch4_fixedveg", "pfch4fire"]  # "es_ssp",


def find_year_of_sign_change(nep_data, years):
    # Input is a timeseries of NEP data
    # Iterate through the data to find the sign change
    for i in range(1, len(nep_data)):
        if nep_data[i - 1] > 0 and nep_data[i] < 0:
            return years[i]
    # Return None if no sign change is found
    return 3000


year_dict = {}
gmt_dict = {}
for kkk, runid in enumerate(runidall):
    for i, scenario in enumerate(scenarios):
        for j, percentile in enumerate(percentiles):
            cubelist = iris.load(
                "output/"
                + runid
                + "_"
                + region
                + "_"
                + percentile
                + "_"
                + scenario
                + ".nc"
            )
            nep = cubelist.extract_cube(iris.Constraint(name="nep"))
            gmt = cubelist.extract_cube(iris.Constraint(name="gmt"))
            nep = nep.extract(year_constraint)
            gmt = gmt.extract(year_constraint)
            years = nep.coord("year").points
            year_dict[(runid, percentile, scenario)] = []
            gmt_dict[(runid, percentile, scenario)] = []
            for realization in range(nep.data.shape[0]):
                gmt_data = gmt.data
                nep_data = nep.data[realization, :]
                year_of_sign_change = find_year_of_sign_change(nep_data, years)
                temp_of_sign_change = find_year_of_sign_change(nep_data, gmt_data)
                # print(f"The year where NEP goes from positive to negative is: {year_of_sign_change}")
                year_dict[(runid, percentile, scenario)].append(year_of_sign_change)
                gmt_dict[(runid, percentile, scenario)].append(temp_of_sign_change)
# gmt_dict

el_again = []
for percentile in percentiles:
    el = []
    for jules in runidall:
        empty_list = []
        for scen in scenarios:
            da = xr.DataArray(
                data=year_dict[(jules, percentile, scen)],
                dims=["realization"],
                coords=dict(
                    scenario=scen,
                    jules=jules,
                    percentile=percentile,
                    realization=range(0, 18),
                ),
            )
            empty_list.append(da)
        all_da = xr.concat(empty_list, dim="scenario")
        el.append(all_da)
    all_da2 = xr.concat(el, dim="jules")
    el_again.append(all_da2)
year_da3 = xr.concat(el_again, dim="percentile")
year_da3.name = "S2S_year"
year_da3.to_netcdf("years_S2S.nc")

el_again = []
for percentile in percentiles:
    el = []
    for jules in runidall:
        empty_list = []
        for scen in scenarios:
            da = xr.DataArray(
                data=gmt_dict[(jules, percentile, scen)],
                dims=["realization"],
                coords=dict(
                    scenario=scen,
                    jules=jules,
                    percentile=percentile,
                    realization=range(0, 18),
                ),
            )
            empty_list.append(da)
        all_da = xr.concat(empty_list, dim="scenario")
        el.append(all_da)
    all_da2 = xr.concat(el, dim="jules")
    el_again.append(all_da2)
gmt_da3 = xr.concat(el_again, dim="percentile")
gmt_da3.name = "S2S_gmt"
gmt_da3.to_netcdf("gmt_S2S.nc")
