import xarray as xr
import iris
from iris.coords import DimCoord
from iris.cube import Cube
from iris import coord_systems
import numpy as np
import matplotlib.colors as mcolors
from plotting_funcs import template_ax
import cartopy.crs as ccrs
from prime_pf_functions import load_mask
from configs import comp_configs
import warnings

warnings.filterwarnings("ignore", module="iris")


def read_cardamom_reccap2(pwddata, res, varname=None, model_cube=None):
    """ """
    var = None
    if varname in ["cs", "cs_gb", "cv"]:
        if varname == "cv":
            var = "cVeg_ensemble"
        else:
            var = "cSOM_ensemble"
        cube = iris.load_cube(
            pwddata + "CARDAMOM/RECCAP2_v0.7/CSTOCK_2001_2019.nc", var
        )
        cube = cube.collapsed("time", iris.analysis.MEAN)  # annual mean
    elif varname in [
        "reco",
        "fFire",
        "nee",
        "nbe",
        "resp_s_to_atmos_gb",
        "gpp_gb",
        "npp_n_gb",
    ]:
        if varname == "reco":
            var = "annual_reco_ensemble"
        if varname == "fFire":
            var = "annual_fFire_ensemble"
        if varname == "nee":
            var = "annual_nee_ensemble"
        if varname == "nbe":
            var = "annual_nbe_ensemble"
        if varname == "resp_s_to_atmos_gb":
            var = "annual_rh_ensemble"
        if varname == "gpp_gb":
            var = "annual_gpp_ensemble"
        if varname == "npp_n_gb":
            var = "annual_npp_ensemble"
        cube = iris.load_cube(pwddata + "CARDAMOM/RECCAP2_v0.7/CFLUX_2001_2019.nc", var)
        cube.convert_units("kg/m2/year")
        cube = cube.collapsed("year", iris.analysis.MEAN)  # annual mean
    else:
        raise ValueError("error reading CARDAMOM data for variable:", varname)

    cube.coord("lon").rename("longitude")
    cube.coord("lat").rename("latitude")
    cube.coord("longitude").long_name = "longitude"
    cube.coord("latitude").long_name = "latitude"
    cube.coord("longitude").var_name = "longitude"
    cube.coord("latitude").var_name = "latitude"
    cube.coord("longitude").units = "degrees"
    cube.coord("latitude").units = "degrees"
    # cube.coord("longitude").points = cube.coord("longitude").points.astype("float64")
    # cube.coord("latitude").points = cube.coord("latitude").points.astype("float64")
    # cube = functions.add_bounds(cube)

    if res in ["N48", "imogenjules"] and model_cube != None:
        cube = cube.regrid(model_cube, iris.analysis.Nearest())
        cube.data.mask = model_cube.data.mask.copy()
    else:
        print("Choose a new resolution with available data")
        # sys.exit()

    cube.attributes["source"] = "CARDAMOM__obs"
    return cube


# def read_card_v14_cube(varname):
#     file = "CARDAMOM_v14/CARDAMOM_S3_mean_annual_MTT_som.nc"
#     cube_low = iris.load_cube(file, "MTT_som_5pc")
#     cube_high = iris.load_cube(file, "MTT_som_95pc")
#     prime_cube = make_prime_cube("nep")
#     for cube in [cube_low, cube_high]:
#             cube.coord("lon").rename("longitude")
#             cube.coord("lat").rename("latitude")
#             cube.coord("longitude").long_name = "longitude"
#             cube.coord("latitude").long_name = "latitude"
#             cube.coord("longitude").var_name = "longitude"
#             cube.coord("latitude").var_name = "latitude"
#             cube.coord("longitude").units = "degrees"
#             cube.coord("latitude").units = "degrees"
#             cube = cube.regrid(prime_cube, iris.analysis.Nearest())
#     da_low = xr.DataArray.from_iris(cube_low)
#     da_low = mask_jules_da(da_low)
#     da_high = xr.DataArray.from_iris(cube_high)
#     da_high = mask_jules_da(da_high)
#     return da_low, da_high


def get_prime_raw(var):
    pwd = "data/"
    file = f"{pwd}pfch4fire_1469_ssp245_{var}_1850_2310.nc"
    ds = xr.open_dataset(file)
    return ds


def make_prime_cube(var):
    file = f"./data/ssp245/ipfch4fire_1469_ssp245_{var}_1850_2310.nc"
    cube = iris.load_cube(file)
    cube.convert_units("kg/m2/year")
    cube = cube.collapsed("realization", iris.analysis.MEAN)
    iris.coord_categorisation.add_year(cube, "time")
    iris.util.promote_aux_coord_to_dim_coord(cube, "year")
    cube = cube.extract(iris.Constraint(year=2005))
    return cube


def make_high_res_target_da():
    """
    Makes a 0.5 degree resolution
    mask of the low resolution reccap region.
    """
    # Define the 'start' and 'end' corners of the desired grid.
    target_sw = (-179.75, -89.75)
    target_ne = (180.25, 90.25)
    # Define how large each grid cell will be.
    grid_resolution = 0.5
    # Create the artificial coordinates.
    target_x_points = np.arange(target_sw[0], target_ne[0], grid_resolution)
    target_y_points = np.arange(target_sw[1], target_ne[1], grid_resolution)
    target_x = DimCoord(target_x_points, standard_name="longitude", units="degrees")
    target_y = DimCoord(target_y_points, standard_name="latitude", units="degrees")
    # north pole is the central equator
    target_x.coord_system = coord_systems.RotatedGeogCS(0, 0)
    target_y.coord_system = coord_systems.RotatedGeogCS(0, 0)
    # Create a target cube from the artificial coordinates.
    target_cube = Cube(
        data=np.zeros([len(target_x.points), len(target_y.points)]),
        dim_coords_and_dims=[(target_x, 0), (target_y, 1)],
    )
    target_cube.coord("latitude").guess_bounds()
    target_cube.coord("longitude").guess_bounds()
    target_da = xr.DataArray.from_iris(target_cube)
    return target_da, target_cube


def mask_jules_cube(jules_cube):
    mask, landfrac = load_mask(region="reccap2")
    jules_cube.data = jules_cube.data * mask.data
    return jules_cube


def mask_jules_da(jules_da):
    mask, landfrac = load_mask(region="reccap2")
    mask = xr.DataArray.from_iris(mask)
    jules = jules_da.where(mask == 1, drop=False)
    return jules


def calc_percent_pixels(binary_mask):
    n_correct_pixels = binary_mask.sum().values
    percent = (n_correct_pixels / 380) * 100
    return percent


# def calc_card_total(c_da):
#     weights


# def mask_jules_da(jules_da):
#     mask, landfrac = load_mask(region = "reccap2")
#     mask = xr.DataArray.from_iris(mask)
#     jules = jules_da.where(mask == 1, drop=True)
#     return jules


def get_prime(var, jules="pfch4", mask=True):
    if jules == "es_ssp":
        jules_filename = "es"
        jules_end_year = "2490"
    elif jules == "pfch4_fixedveg":
        jules_filename = "pfch4"
        jules_end_year = "2310"
    else:
        jules_filename = jules
        jules_end_year = "2310"
    if var == "cue":
        da = calc_jules_cue(jules=jules)
    elif var == "tau_total":
        da = calc_jules_eco_tau(jules=jules)
    elif var == "tau_soil":
        da = calc_jules_soil_tau(jules=jules)
    elif var == "fFireAll":
        pwd = "data/"
        file = f"{pwd}pfch4fire_1469_ssprcmip_ssp245_{var}_1850_2310.nc"
        ds = xr.open_dataset(file, use_cftime=True)
        da = ds[var].sel(time=slice("2000", "2020")).mean(dim=["realization", "time"])
        if mask:
            da = mask_jules_da(da)
    else:
        pwd = f"data/{jules}_1469_ssprcmip_ssp245/"
        file = f"{pwd}imogen-vn7p0_gmtchange_{jules_filename}_1469_ssp245_{var}_1850_{jules_end_year}.nc"
        ds = xr.open_dataset(file, use_cftime=True)
        da = ds[var].sel(time=slice("2000", "2020")).mean(dim=["realization", "time"])
        if mask:
            da = mask_jules_da(da)
    return da


def jules_eval(cardamom_data, jules_data):
    """
    Function to derive whether JULES data
    is within the 5-95 range of CARDAMOM data.
    Both datasets need to be regridded and masked.
    Returns a dataset with a binary measure of
    whether the JULES data is within the range(1)
    or outside the range (0).
    """
    # First step, mask where JULES data is less than CARDAMOM 5th percentile
    # replace with 0 = JULES underestimate
    eval_da = xr.where(cond=jules_data < cardamom_data.sel(quantile=0.05), x=0, y=1)
    # Second step, mask where JULES data is greater than CARDAMOM 95th percentile
    # replace with 2 = JULES overestimate
    eval_da_2 = xr.where(cond=jules_data > cardamom_data.sel(quantile=0.95), x=2, y=1)
    # Third step, combine the two masks, into format where
    # 0 = underestimate
    # 1 = within range
    # 2 = overestimate

    combined_da = eval_da.where(cond=eval_da_2 == 1, other=2)

    # Fourth step, combine mask where
    # 0 = outside range
    # 1 = inside range
    cond = (eval_da == 1) & (eval_da_2 == 1)
    binary_da = xr.where(cond=cond, x=1, y=0)
    # mask_jules_da(eval_da), mask_jules_da(eval_da_2),
    return mask_jules_da(binary_da), mask_jules_da(combined_da)


def jules_eval_v14(cardamom_data_low, cardamom_data_high, jules_data):
    """
    Function to derive whether JULES data
    is within the 5-95 range of CARDAMOM data.
    Both datasets need to be regridded and masked.
    Returns a dataset with a binary measure of
    whether the JULES data is within the range(1)
    or outside the range (0).
    """
    # First step, mask where JULES data is less than CARDAMOM 5th percentile
    # replace with 0 = JULES underestimate
    eval_da = xr.where(cond=jules_data < cardamom_data_low, x=0, y=1)
    # Second step, mask where JULES data is greater than CARDAMOM 95th percentile
    # replace with 2 = JULES overestimate
    eval_da_2 = xr.where(cond=jules_data > cardamom_data_high, x=2, y=1)
    # Third step, combine the two masks, into format where
    # 0 = underestimate
    # 1 = within range
    # 2 = overestimate

    combined_da = eval_da.where(cond=eval_da_2 == 1, other=2)

    # Fourth step, combine mask where
    # 0 = outside range
    # 1 = inside range
    cond = (eval_da == 1) & (eval_da_2 == 1)
    binary_da = xr.where(cond=cond, x=1, y=0)
    # mask_jules_da(eval_da), mask_jules_da(eval_da_2),
    return mask_jules_da(binary_da), mask_jules_da(combined_da)


def jules_eval_nep(cardamom_data, jules_data):
    """
    Function to derive whether JULES data
    is within the 5-95 range of CARDAMOM data.
    Both datasets need to be regridded and masked.
    Returns a dataset with a binary measure of
    whether the JULES data is within the range(1)
    or outside the range (0).
    """
    # First step, mask where JULES data is less than CARDAMOM 5th percentile
    # replace with 0 = JULES underestimate
    eval_da = xr.where(cond=jules_data > cardamom_data.sel(quantile=0.05), x=0, y=1)
    # Second step, mask where JULES data is greater than CARDAMOM 95th percentile
    # replace with 2 = JULES overestimate
    eval_da_2 = xr.where(cond=jules_data < cardamom_data.sel(quantile=0.95), x=2, y=1)
    # Third step, combine the two masks, into format where
    # 0 = underestimate
    # 1 = within range
    # 2 = overestimate

    combined_da = eval_da.where(cond=eval_da_2 == 1, other=2)

    # Fourth step, combine mask where
    # 0 = outside range
    # 1 = inside range
    cond = (eval_da == 1) & (eval_da_2 == 1)
    binary_da = xr.where(cond=cond, x=1, y=0)
    # mask_jules_da(eval_da), mask_jules_da(eval_da_2),
    return mask_jules_da(binary_da), mask_jules_da(combined_da)


def calc_binary(jules_var_name):
    if jules_var_name == "cue":
        card_da, jules_da = calc_cue()
    elif jules_var_name == "tau_soil":
        card_da, jules_da = calc_soil_tau()
    else:
        jules_da = get_prime(jules_var_name)
        card_cube = read_cardamom_reccap2(
            pwddata="/data/CARDAMOM/",
            varname=comp_configs[jules_var_name]["card_name"],
            res="N48",
            model_cube=make_prime_cube("nep"),
        )
        card_da = xr.DataArray.from_iris(card_cube)
    if comp_configs[jules_var_name]["unit_conv"]:
        jules_da = jules_da * comp_configs[jules_var_name]["conv_factor"]
    if jules_var_name == "nep":
        jules_da = 0 - jules_da
        # card_da = 0 - card_da
    binary_da, combined_da = jules_eval(card_da, jules_da)
    return binary_da, combined_da  # , jules_da, card_da


def plot_binary(binary_da, var):
    fig, ax = template_ax()
    binary_da.plot(ax=ax, transform=ccrs.PlateCarree(), cmap="RdYlGn")
    ax.set_title("")
    percent = calc_percent_pixels(binary_da)
    ax.text(s=f"{percent:.1f}% correct", x=0.02, y=0.02, transform=ax.transAxes)
    ax.set_title(f"JULES pixels within 5th-95th\nVariable: {var}", loc="left")
    return fig, ax


def plot_binary_to_ax(binary_da, var, ax, label=True):
    # fig, ax = template_ax()
    binary_da.plot(
        ax=ax, transform=ccrs.PlateCarree(), cmap="RdYlGn", cbar_kwargs={"shrink": 0.5}
    )
    ax.set_title("")
    if label:
        percent = calc_percent_pixels(binary_da)
        ax.text(s=f"{percent:.1f}% correct", x=0.02, y=0.02, transform=ax.transAxes)
    # ax.set_title(f"JULES pixels within 5th-95th\nVariable: {var}",CARDAMOM_v14/
    # loc="left")
    return ax


def plot_dir_of_change(combined_da, ax):
    positive = xr.where(combined_da == 2, x=1, y=np.nan)
    negative = xr.where(combined_da == 0, x=1, y=np.nan)
    ax.pcolor(
        positive.longitude,
        positive.latitude,
        positive.values,
        hatch="+++",
        alpha=0,
        transform=ccrs.PlateCarree(),
    )
    ax.pcolor(
        negative.longitude,
        negative.latitude,
        negative.values,
        hatch="---",
        edgecolor="white",
        alpha=1,
        transform=ccrs.PlateCarree(),
    )


def calc_binary_nep(jules_var_name):
    jules_da = get_prime(jules_var_name)
    card_cube = read_cardamom_reccap2(
        pwddata="/data/CARDAMOM/",
        varname=comp_configs[jules_var_name]["card_name"],
        res="N48",
        model_cube=make_prime_cube("nep"),
    )
    card_da = xr.DataArray.from_iris(card_cube)
    jules_da = jules_da * comp_configs[jules_var_name]["conv_factor"]
    jules_da = 0 - jules_da
    # card_da = 0 - card_da
    binary_da, combined_da = jules_eval_nep(card_da, jules_da)
    return binary_da, combined_da  # , jules_da, card_da


def calc_cue():
    card_cube_gpp = read_cardamom_reccap2(
        pwddata="/data/CARDAMOM/",
        varname=comp_configs["gpp"]["card_name"],
        res="N48",
        model_cube=make_prime_cube("nep"),
    )
    da_gpp = xr.DataArray.from_iris(card_cube_gpp)
    da_gpp = mask_jules_da(da_gpp)
    card_cube_npp = read_cardamom_reccap2(
        pwddata="/data/CARDAMOM/",
        varname=comp_configs["npp"]["card_name"],
        res="N48",
        model_cube=make_prime_cube("nep"),
    )
    da_npp = xr.DataArray.from_iris(card_cube_npp)
    da_npp = mask_jules_da(da_npp)
    card_cue = da_npp / da_gpp
    prime_npp = get_prime("npp")
    prime_gpp = get_prime("gpp")
    prime_cue = mask_jules_da(prime_npp / prime_gpp)
    return card_cue, prime_cue


def calc_jules_cue(jules="pfch4"):
    """
    Manual calculate CUE for JULES
    """
    prime_npp = get_prime("npp", jules=jules)
    prime_gpp = get_prime("gpp", jules=jules)
    prime_cue = mask_jules_da(prime_npp / prime_gpp)
    return prime_cue


def calc_jules_soil_tau(jules="pfch4"):
    """
    Manually calculate soil tau for JULES
    """
    prime_soil = get_prime("cSoil", jules=jules)
    prime_rh = get_prime("rh", jules=jules)
    prime_tau_soil = mask_jules_da(prime_soil / (prime_rh * 360 * 24 * 60 * 60))
    return prime_tau_soil


def calc_jules_eco_tau(jules="pfch4"):
    """
    Manually calculate whole ecosystem tau for JULES
    """
    prime_soil = get_prime("cSoil", jules=jules)
    prime_veg = get_prime("cVeg", jules=jules)
    prime_rh = get_prime("rh", jules=jules)
    prime_npp = get_prime("npp", jules=jules)
    prime_gpp = get_prime("gpp", jules=jules)
    prime_ra = prime_gpp - prime_npp
    prime_tau_eco = mask_jules_da(
        prime_soil
        + prime_veg
        / ((prime_rh * 360 * 24 * 60 * 60) + (prime_ra * 360 * 24 * 60 * 60))
    )
    return prime_tau_eco


def calc_soil_tau():
    card_cube_soil = read_cardamom_reccap2(
        pwddata="/data/CARDAMOM/",
        varname=comp_configs["cSoil"]["card_name"],
        res="N48",
        model_cube=make_prime_cube("nep"),
    )
    da_soil = xr.DataArray.from_iris(card_cube_soil)
    da_soil = mask_jules_da(da_soil)
    card_cube_rh = read_cardamom_reccap2(
        pwddata="/data/CARDAMOM/",
        varname=comp_configs["rh"]["card_name"],
        res="N48",
        model_cube=make_prime_cube("nep"),
    )
    da_rh = xr.DataArray.from_iris(card_cube_rh)
    da_rh = mask_jules_da(da_rh)
    card_tau_soil = da_soil / da_rh
    prime_soil = get_prime("cSoil")
    prime_rh = get_prime("rh")
    prime_tau_soil = mask_jules_da(prime_soil / (prime_rh * 360 * 34 * 60 * 60))
    return card_tau_soil, prime_tau_soil


def add_shading(ax, region, shading):
    mask, landfrac = load_mask(region=region)
    da = xr.DataArray.from_iris(mask)
    ax.pcolor(
        da.longitude,
        da.latitude,
        da.values,
        hatch=shading,
        alpha=1,
        edgecolor="white",
        transform=ccrs.PlateCarree(),
        label=region,
    )


def read_card_v14_cube(varname, perc):
    file = "/data/CARDAMOM/CARDAMOM_S3_mean_annual_MTT_som.nc"
    cube_low = iris.load_cube(file, "MTT_som_5pc")
    cube_high = iris.load_cube(file, "MTT_som_95pc")
    prime_cube = make_prime_cube("nep")
    for cube in [cube_low, cube_high]:
        # cube.coord("lon").rename("longitude")
        # cube.coord("lat").rename("latitude")
        cube.coord("longitude").long_name = "longitude"
        cube.coord("latitude").long_name = "latitude"
        cube.coord("longitude").var_name = "longitude"
        cube.coord("latitude").var_name = "latitude"
        cube.coord("longitude").units = "degrees"
        cube.coord("latitude").units = "degrees"
        cube = cube.collapsed("year", iris.analysis.MEAN)
        cube = cube.regrid(prime_cube, iris.analysis.Nearest())
    da_low = xr.DataArray.from_iris(cube_low)
    da_low = mask_jules_da(da_low)
    da_high = xr.DataArray.from_iris(cube_high)
    da_high = mask_jules_da(da_high)
    return da_low, da_high


def use_cube_mask(cube_to_mask, mask):
    """
    Mask an iris cube with an another iris cube.
    Returns data from the original iris cube which is within
    the mask.
    Can be high or low resolution.
    """
    mask = mask.data.mask
    new_cube = cube_to_mask.copy()
    new_cube.data = np.ma.masked_array(cube_to_mask.data, mask=mask)
    return new_cube


def prep_cube(cube):
    cube.coord("longitude").long_name = "longitude"
    cube.coord("latitude").long_name = "latitude"
    cube.coord("longitude").var_name = "longitude"
    cube.coord("latitude").var_name = "latitude"
    cube.coord("longitude").units = "degrees"
    cube.coord("latitude").units = "degrees"
    cube.coord("longitude").coord_system = coord_systems.RotatedGeogCS(0, 0)
    cube.coord("latitude").coord_system = coord_systems.RotatedGeogCS(0, 0)
    return cube


def calc_cube_total(cube):
    # cube.coord("latitude").guess_bounds()
    # cube.coord("longitude").guess_bounds()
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


def read_cardamom_v14(varname, percentile):
    """
    Open a CARDAMOM V14 variable, take the time mean,
    mask at native CARDAMOM high resolution then regrid
    to JULES native low resolution.
    Returns both the high resolution masked da and the
    low resolution masked da.
    """

    # open and prep file
    card_filename = comp_configs[varname]["card_name"]
    card_varname = comp_configs[varname]["card_varname"]
    pwd = "/data/CARDAMOM/"
    file = f"{pwd}CARDAMOM_S3_{card_filename}.nc"
    cube = iris.load_cube(file, f"{card_varname}_{percentile}")
    cube.coord("longitude").long_name = "longitude"
    cube.coord("latitude").long_name = "latitude"
    cube.coord("longitude").var_name = "longitude"
    cube.coord("latitude").var_name = "latitude"
    cube.coord("longitude").units = "degrees"
    cube.coord("latitude").units = "degrees"
    if varname == "cue" or varname == "tau_soil" or varname == "tau_total":
        cube = cube.collapsed("year", iris.analysis.MEAN)
    else:
        cube = cube.collapsed("time", iris.analysis.MEAN)
    cube.coord("latitude").guess_bounds()
    cube.coord("longitude").guess_bounds()
    high_res_total = calc_cube_total(cube)
    print(
        f"{varname} {percentile} high res total: {high_res_total.data} {high_res_total.units}"
    )
    # make high and low res masks

    mask, land_frac = load_mask(region="reccap2")
    mask = prep_cube(mask)
    prime_cube = make_prime_cube("nep")
    target_da, target_cube = make_high_res_target_da()
    high_res_mask = mask.regrid(target_cube, iris.analysis.Nearest())

    # high res mask
    # high_res_da = xr.DataArray.from_iris(cube)
    # high_res_da = mask_jules_da(high_res_da)
    high_res_cube = use_cube_mask(cube, high_res_mask)
    # if comp_configs[varname]["unit_conv"]:
    #     print("converting unit")
    #     high_res_cube.convert_units("Gt.m-2.yr-1")
    high_res_da = xr.DataArray.from_iris(high_res_cube)

    # regrid and low res

    cube = cube.regrid(prime_cube, iris.analysis.Nearest())
    low_res_cube = use_cube_mask(cube, mask)
    low_res_total = calc_cube_total(cube)
    print(
        f"{varname} {percentile} low res total: {low_res_total.data} {low_res_total.units}"
    )
    low_res_da = xr.DataArray.from_iris(low_res_cube)

    return high_res_da, low_res_da


# def calc_new_card_soil_tau_manual():
#     card_soil_low = read_cardamom_v14(varname="cSoil", percentile="5pc")
#     card_resp_low = read_cardamom_v14(varname="rh", percentile="5pc") *360*24*60*60
#     card_soil_high = read_cardamom_v14(varname="cSoil", percentile="95pc")
#     card_resp_high = read_cardamom_v14(varname="rh", percentile="95pc") *360*24*60*60
#     card_low_tau = card_soil_low / card_resp_low
#     card_high_tau = card_soil_high / card_resp_high
#     unused, prime_tau = calc_soil_tau()
#     binary, combined = jules_eval_v14(card_low_tau, card_high_tau, prime_tau)
#     return card_low_tau, card_high_tau, prime_tau, combined, binary


def calc_new_card_soil_tau_manual():
    card_soil_low = read_cardamom_v14(varname="cSoil", percentile="5pc")
    card_resp_low = (
        read_cardamom_v14(varname="rh", percentile="5pc") * 360 * 24 * 60 * 60
    )
    card_soil_high = read_cardamom_v14(varname="cSoil", percentile="95pc")
    card_resp_high = (
        read_cardamom_v14(varname="rh", percentile="95pc") * 360 * 24 * 60 * 60
    )
    card_low_tau = card_soil_low / card_resp_low
    card_high_tau = card_soil_high / card_resp_high
    unused, prime_tau = calc_soil_tau()
    binary, combined = jules_eval_v14(card_low_tau, card_high_tau, prime_tau)
    return (
        card_low_tau,
        card_high_tau,
        prime_tau,
        combined,
        binary,
        card_soil_low,
        card_soil_high,
        card_resp_low,
        card_resp_high,
    )


# lower_color = ()
colors = ["tab:pink", "tab:green", "m"]
cmap = mcolors.ListedColormap(colors)


def plot_combined(combined_da, ax, show_cbar=True):
    plot = combined_da.plot(
        ax=ax,
        cmap=cmap,
        alpha=1,
        vmin=0,
        vmax=3,
        transform=ccrs.PlateCarree(),
        cbar_kwargs={
            "shrink": 0.5,
            "orientation": "horizontal",
            "ticks": [0.5, 1.5, 2.5],
            "aspect": 5,
            "pad": 0.05,
            #    "ticklength": 0
        },
    )
    if show_cbar:
        cbar = plot.colorbar
        cbar.ax.get_xaxis().set_ticks([0.5, 1.5, 2.5])
        cbar.ax.set_xticklabels(["Below", "Within", "Above"])
        cbar.ax.tick_params(which="major", length=0)
        cbar.set_label("JULES-pf compared to CARDAMOM 2.5th-97.5th")
        ax.set_title("")
    else:
        cbar = plot.colorbar
        cbar.remove()
