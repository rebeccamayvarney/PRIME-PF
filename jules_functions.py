import iris
import iris.coords as icoords
import numpy as np
import sys

# import jules
import os
import xarray as xr
import iris.coord_categorisation

TEMP_FRESH_WATER_FREEZES = 273.15  # in K
# https://gmd.copernicus.org/articles/15/1633/2022/#Ch1.S2.SS3
# fc = 0.56, Density of dpm/rpm Carbon in kg m-3  = 35 and Density of bio/hum in kg m-3  = 211
RHO_DPM_RPM_TIMES_FC = 19.6  # Density of dpm/rpm in kg m-3 (35 * 0.56, 0.56 being the fraction of organic matter that is carbon)
RHO_BIO_HUM_TIMES_FC = 118.0  # Density of bio/hum in kg m-3 (211 * 0.56)


# #####################################################################
# #####################################################################
def get_land_points(xds1, lat_lon_points):
    """
    Get the index of the land point with the smallest distance to
        each latitude & longitude point.

    Parameters:
        xds1 (xarray.Dataset): Dataset containing latitude and longitude information.
        lat_lon_points (list): List of latitude and longitude points.

    Returns:
        list: List of indices corresponding to the land points with the
              smallest distance to each given point.
    """
    results = []
    for point in lat_lon_points:
        lat, lon = point
        # Calculate the distance to each land point
        distances = np.sqrt((xds1.latitude - lat) ** 2 + (xds1.longitude - lon) ** 2)
        # Find the index of the land point with the smallest distance
        min_distance_index = distances.argmin(dim="land").values.item()
        results.append(min_distance_index)
    return results


# #####################################################################
# #####################################################################
def reduce_landpoints(min_lat, max_lat, min_lon, max_lon, xds1):
    """
    Selects land points within the specified latitude and longitude
       range from the given dataset.

    Parameters:
    - min_lat (float): Minimum latitude value.
    - max_lat (float): Maximum latitude value.
    - min_lon (float): Minimum longitude value.
    - max_lon (float): Maximum longitude value.
    - xds1 (xarray.Dataset): Input dataset.

    Returns:
    - xarray.Dataset: Subset of the input dataset containing only
                       land points within the specified range.
    """
    lat_name = "latitude" if "latitude" in xds1.coords else "lat"
    lon_name = "longitude" if "longitude" in xds1.coords else "lon"

    criteria = (
        (xds1[lat_name] > min_lat)
        & (xds1[lat_name] < max_lat)
        & (xds1[lon_name] > min_lon)
        & (xds1[lon_name] < max_lon)
    )

    if "land" in xds1.dims:
        xds1_sel = xds1.sel(
            land=(
                xds1.land.where(criteria)[~np.isnan(xds1.land.where(criteria))]
            ).astype(int)
        )
    else:
        xds1_sel = xds1.where(criteria, drop=True)

    return xds1_sel


# #####################################################################
# #####################################################################
def conv_360days_to_sec(cube):
    def conv360(cube):
        cube.data = cube.core_data() / (86400.0 * 360.0)
        cube.units = "kg m-2 s-1"
        return cube

    if isinstance(cube, iris.cube.Cube):
        if "360" in cube.units.__str__():
            cube = conv360(cube)
    elif isinstance(cube, iris.cube.CubeList):
        for i, c in enumerate(cube):
            if "360" in c.units.__str__():
                cube[i] = conv360(c)
    return cube


# #####################################################################
# ###############################################################
def check_dim_coords(filename, DIM_SOIL_LEVELS, NO_LAND_TYPES):
    """check no soil levels and no veg types"""
    try:
        if isinstance(filename, list):
            ds = xr.open_dataset(filename[0])
        else:
            ds = xr.open_dataset(filename)
    except:
        file_to_report = filename[0] if isinstance(filename, list) else filename
        raise IOError(f"File not found: {file_to_report}")
    if "soil" in ds.dims:
        # print("'soil' dimension has size:", ds.sizes["soil"])
        if ds.sizes["soil"] != DIM_SOIL_LEVELS:
            raise ValueError(
                f"soil dimension has size {ds.sizes['soil']} not {DIM_SOIL_LEVELS}\n"
                f"Change to DIM_SOIL_LEVELS to {ds.sizes['soil']} in code"
            )
    if "type" in ds.dims:
        # print("'type' dimension has size:", ds.sizes["type"])
        if ds.sizes["type"] != NO_LAND_TYPES:
            raise ValueError(
                f"type dimension has size {ds.sizes['type']} not {NO_LAND_TYPES}\n"
                f"Change NO_LAND_TYPES to {ds.sizes['type']} in code"
            )
    ds.close()


# ###############################################################
# ###############################################################
def calc_dz_extra(cube_cs):
    """
    with accumulate_soil calculate dz_extra from cs
    change in surface elevation
    """
    # assuming pool 1 and 2
    cube_lit = cube_cs.extract(
        iris.Constraint(scpool=lambda cell: cell < 2.5)
    ).collapsed("scpool", iris.analysis.SUM)
    # assuming pool 3 and 4
    cube_om = cube_cs.extract(
        iris.Constraint(scpool=lambda cell: cell > 2.5)
    ).collapsed("scpool", iris.analysis.SUM)
    cube_dz_extra = cube_lit / RHO_DPM_RPM_TIMES_FC + cube_om / RHO_BIO_HUM_TIMES_FC

    all_coord_names = [coord.name() for coord in cube_cs.coords()]
    if "sclayer" in all_coord_names:
        cube_dz_extra = cube_dz_extra.collapsed("sclayer", iris.analysis.SUM)
    elif "depth" in all_coord_names:
        cube_dz_extra = cube_dz_extra.collapsed("depth", iris.analysis.SUM)
    else:
        cube_dz_extra = None
    cube_dz_extra.units = "m"
    cube_dz_extra.long_name = "dz_extra"
    return cube_dz_extra


# ###############################################################
# ###############################################################
def make_forg_mass(cube_cs, cube_csdz, soil_thick):
    """bulk density of 1500 kg m-3
    Calculate mineral volume fraction and mineral mass fraction
    soil_minvol_soilt_1pt = 1.0 - f_org
    soil_minmass_soilt_1pt = soil_minvol_soilt_1pt * 1500.0 /
                          (soil_minvol_soilt_1pt * 1500.0 + bd_org * f_org)
    no compression
    cube_csdz is the volume fraction of organic material in each soil layer:
    """
    mdens = 1500.0  # mineral soil density (kg/m3)
    cfrac = 0.56  # Fraction of C in organic material

    forg = cube_csdz.copy()
    soil_thick_withdzextra = soil_thick.copy()
    soil_thick_withdzextra[-1] += np.sum(cube_csdz.data)
    forg.data = forg.data / soil_thick_withdzextra
    forg.var_name = "forg"
    forg.units = "1"
    forg.data[forg.data < 0.0] = 0.0
    fmin = forg.copy()
    fmin.data = 1.0 - forg.data

    bd_org = (1 / 0.56) * cube_cs / cube_csdz
    bd_org.data[bd_org.data > 210] = 210
    # dont understand this line
    idxsel = np.where(cube_csdz.data < 1e-4)[0]
    bd_org.data[idxsel] = (1 / cfrac) / soil_thick[idxsel]
    # bd_org.var_name="bulk_density_organic_matter"
    # bd_org.units="kg/m3"
    fminmass = fmin.copy()
    fminmass.data = fmin.data * mdens / (fmin.data * mdens + bd_org.data * forg.data)
    # qplt.plot(fminmass)
    forgmass = fminmass.copy()
    forgmass.data = 1.0 - fminmass.data
    forgmass.data[forgmass.data < 0.0] = 0.0
    return forgmass


# ############################################################################
# ############################################################################
def define_types(ntypein):
    # Simulated vegetation fractional cover
    if ntypein == 14:
        types = {
            0: "bl_dec_tree",
            1: "trop_bl_eg_tree",
            2: "temp_bl_eg_tree",
            3: "nl_dec_tree",
            4: "nl_eg_tree",
            5: "c3_grass",
            6: "arctic_grass",
            7: "c4_grass",
            8: "dec_shrubs",
            9: "eg_shrubs",
            10: "urban",
            11: "lake",
            12: "soil",
            13: "ice",
        }
        grasses = [5, 6, 7]
        trees = [0, 1, 2, 3, 4]
        shrubs = [8, 9]
        bare = 12
    # else:
    #     raise ValueError("Im confused as th whic order things are in")

    # elif ntypein == 13:
    #     types = {
    #         0: "trop_bl_eg_tree",
    #         1: "temp_bl_eg_tree",
    #         2: "bl_dec_tree",
    #         3: "nl_eg_tree",
    #         4: "nl_dec_tree",
    #         5: "c3_grass",
    #         6: "c4_grass",
    #         7: "eg_shrubs",
    #         8: "dec_shrubs",
    #         9: "urban",
    #         10: "lake",
    #         11: "soil",
    #         12: "ice",
    #     }
    #     grasses = [5, 6]
    #     trees = [0, 1, 2, 3, 4]
    #     shrubs = [7, 8]
    #     bare = 11

    elif ntypein in [17, 27]:
        types = {
            0: "bl_dec_tree",
            1: "trop_bl_eg_tree",
            2: "temp_bl_eg_tree",
            3: "nl_dec_tree",
            4: "nl_eg_tree",
            5: "c3_grass",
            6: "c3_crop",
            7: "c3_pasture",
            8: "c4_grass",
            9: "c4_crop",
            10: "c4_pasture",
            11: "dec_shrubs",
            12: "eg_shrubs",
            13: "urban",
            14: "lake",
            15: "soil",
            16: "ice",
        }
        grasses = [5, 6, 7, 8, 9, 10]
        trees = [0, 1, 2, 3, 4]
        shrubs = [11, 12]
        bare = 15
        if ntypein == 27:
            for i in range(17, 27):
                types[i] = f"ice_{i}"
    else:
        raise ValueError(f"{ntypein} given, this is not defined in 'define_types'")

    if ntypein < 20:
        npft = len(types) - 4
    else:
        npft = len(types) - 14

    return types, grasses, trees, shrubs, bare, npft


# #############################################################################
# #############################################################################
def make_depth_coord(soil_thick):
    depths = np.zeros(len(soil_thick))
    depth_lower = np.zeros(len(soil_thick))
    depth_upper = np.zeros(len(soil_thick))
    depths[0] = soil_thick[0] / 2.0
    depth_lower[0] = 0
    depth_upper[0] = soil_thick[0]

    for ijk in np.arange(1, len(soil_thick)):
        # print(ijk, soil_thick[0:ijk], soil_thick[ijk])
        depths[ijk] = (
            depths[ijk - 1] + soil_thick[ijk - 1] / 2.0 + soil_thick[ijk] / 2.0
        )
        depth_lower[ijk] = np.sum(soil_thick[0:ijk])
        depth_upper[ijk] = np.sum(soil_thick[0 : ijk + 1])

    depth_coord = icoords.DimCoord(
        depths,
        bounds=np.array([depth_lower, depth_upper]).T,
        standard_name="depth",
        units="m",
    )

    return depth_coord


# #############################################################################
# #############################################################################
def calc_mid_from_dz_depth(soil_thick):
    """
    get depths of middle point in each layer from soil thickness
    """
    mid_depth = soil_thick.copy()
    mid_depth[0] = soil_thick[0] / 2.0
    for ijk in np.arange(1, len(soil_thick)):
        mid_depth[ijk] = (
            mid_depth[ijk - 1] + soil_thick[ijk - 1] / 2.0 + soil_thick[ijk] / 2.0
        )

    return mid_depth


# ############################################################################
# ############################################################################
def define_soil_profile(dim_soil):
    """
    define soil thickness and middle of soil layers
    """
    layers20 = np.array(
        [
            0.05000000,
            0.09012505,
            0.12721053,
            0.16245048,
            0.19637876,
            0.22929710,
            0.26139865,
            0.29281714,
            0.32365039,
            0.35397289,
            0.38384314,
            0.41330824,
            0.44240686,
            0.47117131,
            0.49962893,
            0.52780316,
            0.55571432,
            0.58338013,
            0.61081623,
            0.63803647,
        ]
    )
    layers14 = np.array(
        [0.1, 0.2, 0.2, 0.2, 0.3, 0.3, 0.3, 0.4, 0.4, 0.4, 1.0, 1.0, 3.0, 3.0]
    )

    standard = np.array([0.1, 0.25, 0.65, 2.0])

    if dim_soil == 20:
        soil_thick = layers20
    elif dim_soil == 14:
        soil_thick = layers14
    elif dim_soil == 4:
        soil_thick = standard

    depths = calc_mid_from_dz_depth(soil_thick)

    return depths, soil_thick


# ############################################################################
# ############################################################################


def calc_cveg(canht, frac, npft):
    """calculate veg C - calc_c_comps_triffid
    lai_bal_pft = (a_ws(n) * eta_sl(n) * ht / a_wl(n))**(1.0 / (b_wl(n) - 1.0))
    IF (l_trait_phys) THEN
    leaf = cmass * lma(n) * lai_bal_pft
    ELSE
    leaf = sigl(n) * lai_bal_pft
    END IF
    root = leaf
    wood = a_wl(n) * (lai_bal_pft**b_wl(n))
    c_veg = leaf + root + wood"""

    print(
        "just checking veg properties are correct - cmass, b_wl, a_wl, a_ws, lma, eta_sl"
    )
    # input("Press Enter to continue if happy with parameters...")

    cmass = 0.4

    if npft == 10:
        b_wl = np.full(npft, 1.667)
        eta_sl = np.full(npft, 0.01)
        a_wl = [0.78, 0.845, 0.78, 0.8, 0.65, 0.005, 0.005, 0.005, 0.13, 0.13]
        a_ws = [12, 13, 12, 10, 10, 1, 1, 1, 13, 13]
        lma = [
            0.0823,
            0.1039,
            0.1403,
            0.1006,
            0.2263,
            0.0495,
            0.045,
            0.137,
            0.0709,
            0.1515,
        ]
    elif npft == 13:
        b_wl = np.full(npft, 1.667)
        eta_sl = np.full(npft, 0.01)
        a_wl = [
            0.78,
            0.845,
            0.78,
            0.8,
            0.65,
            0.005,
            0.005,
            0.005,
            0.005,
            0.005,
            0.005,
            0.13,
            0.13,
        ]
        lma = [
            0.0823,
            0.1039,
            0.1403,
            0.1006,
            0.2263,
            0.0495,
            0.0495,
            0.0495,
            0.137,
            0.137,
            0.137,
            0.0709,
            0.1515,
        ]
        a_ws = [12, 13, 12, 10, 10, 1, 1, 1, 1, 1, 1, 13, 13]
    else:
        raise ValueError("need parameters for " + str(npft) + " PFTs")

    cubelist_cveg = iris.cube.CubeList([])
    for ipft in np.arange(0, len(a_wl)):
        lai_bal = (a_ws[ipft] * eta_sl[ipft] * canht[ipft] / a_wl[ipft]) ** (
            1.0 / (b_wl[ipft] - 1.0)
        )
        leafc = cmass * lma[ipft] * lai_bal
        rootc = leafc
        woodc = a_wl[ipft] * (lai_bal ** b_wl[ipft])
        cveg = woodc + leafc + rootc
        cubelist_cveg.append(cveg)
    cveg = cubelist_cveg.merge_cube()
    # Check if the maximum value of frac is greater than 1
    if np.ma.max(frac.data) > 1:
        cveg.data = cveg.data * frac.data / 100.0
    else:
        cveg.data = cveg.data * frac.data
    cveg = cveg.collapsed("pft", iris.analysis.SUM)
    cveg.units = "kg m-2"
    cveg.var_name = "cv"
    cveg.long_name = "Vegetation carbon"
    return cveg


# ############################################################################
# ############################################################################
def jules_process(
    cube,
    field=None,
    filename=None,
    depth_coord=None,
    l_calculate_dz_extra=False,
    l_sum_scpool=True,
):
    conv_360days_to_sec(cube)  # convert from /360 days to /year

    if cube.units == "kg C m-2":
        cube.units = "kg m-2"
    if cube.units == "10^-9 kg m-2 s-1":
        cube = cube * 1e-9
        cube.units = "kg m-2 s-1"
        cube.convert_units("kg/m2/year")
    if cube.units == "kg m-2 s-1":
        cube.convert_units("kg/m2/year")
    if cube.var_name in ["cs", "ns", "n_inorg", "cs_gb", "ns_gb", "n_inorg_gb"]:
        cube.data.mask[cube.data > 1e3] = True  ######WARNIGN ERROR CORRECTION #####
        cube.units = "kg m-2"
    if cube.var_name in ["zw"]:
        cube.units = "m"
    if cube.var_name in ["frac_agr", "clay", "frac", "frac_past"]:
        cube.data = cube.core_data() * 100.0
        cube.units = "%"
    if cube.var_name in ["pop_den", "flash_rate"]:
        cube.units = "1/km2"
    cube = iris.util.squeeze(cube)

    if cube.var_name == "n_gas":
        cube = cube.collapsed("sclayer", iris.analysis.SUM)

    # calculate dz_extra
    cube_dz_extra = None
    if l_calculate_dz_extra:
        if cube.var_name == "cs":
            cube_dz_extra = calc_dz_extra(cube)

    all_coord_names = [coord.name() for coord in cube.coords()]

    if l_sum_scpool:
        if "scpool" in all_coord_names:
            cube = cube.collapsed("scpool", iris.analysis.SUM)
            # cube = cube[1]
            # print(cube)

    if "sclayer" in all_coord_names:
        if len(cube.coord("sclayer").points) > 1:
            if depth_coord is None:
                sys.exit("error - need to add a depth coordinate")
            sclayer_dims = cube.coord_dims("sclayer")
            cube.remove_coord("sclayer")
            cube.add_dim_coord(depth_coord, sclayer_dims)
        else:
            cube.remove_coord("sclayer")

    if "time" in all_coord_names:
        if "year" not in all_coord_names:
            # try:
            iris.coord_categorisation.add_year(cube, "time")
        # except:
        #     pass
        if "month" not in all_coord_names:
            try:
                iris.coord_categorisation.add_month(cube, "time")
            except:
                pass
        if "month_number" not in all_coord_names:
            try:
                iris.coord_categorisation.add_month_number(cube, "time")
            except:
                pass

    if "soil" in all_coord_names:
        cube.remove_coord("soil")
        if depth_coord is None:
            sys.exit("error - need to add a depth coordinate")
        if "time" in all_coord_names and len(cube.coord("time").points) > 1:
            cube.add_dim_coord(depth_coord, 1)
        else:
            cube.add_dim_coord(depth_coord, 0)

    if "bedrock" in all_coord_names:
        bedrock_dz = 0.5
        bedrock_depths = (
            max(depth_coord.points) + np.arange(0, 100) * bedrock_dz + bedrock_dz / 2.0
        )
        cube.coord("bedrock").points = bedrock_depths

    if cube.var_name in "soilcarb_age":
        cube.data = cube.core_data() / 360
        raise ("check soil_carb_age erhere")
        cube.units = "years"
    if cube_dz_extra is not None:
        return cube, cube_dz_extra
    else:
        return cube


# ############################################################################
# ############################################################################
def jules_time_callback(cube, field, filename):
    """
    Call back function for reading
    Convert 360 day units to s
    Round time bounds to nearest day, change time coord points to
    be midway between the bounds
    """
    raise ("jules_time_callback not required")
    all_coord_names = [coord.name() for coord in cube.coords()]
    if "time" in all_coord_names:
        if cube.cell_methods[0].coord_names[0] == "time":
            # print(cube.cell_methods[0].method)
            if cube.cell_methods[0].method in ["mean", "maximum", "minimum", "sum"]:
                cube.coord("time").bounds = 3600 * (
                    np.rint(cube.coord("time").bounds.astype("int64") / 3600.0)
                )
                cube.coord("time").points = (
                    cube.coord("time").bounds[:, 0] + cube.coord("time").bounds[:, 1]
                ) / 2.0


# ############################################################################
# ############################################################################
def load_cubelist_to_cube(filename):
    raise ValueError("import from functions")


# ############################################################################
# ############################################################################
def jules_load_cubelist_to_cube(filename, *args, **kwargs):
    raise ValueError("this function uses jules.load and not jules_xarray.load")
    cube = jules.load(filename, *args, **kwargs)
    if isinstance(cube, iris.cube.CubeList):
        for ijk in np.arange(0, int(len(cube))):
            for key in list(cube[ijk].attributes.keys()):
                del cube[ijk].attributes[key]
            if ijk > 0:
                cube[ijk].coord("time").convert_units(cube[0].coord("time").units)
        cube = cube.concatenate_cube()
    return cube


# ############################################################################
# ############################################################################
def read_paleo_jules(pwd, siteid, perturb, max_iter, var, depth_coord):
    variable_cons = iris.Constraint(cube_func=(lambda c: c.var_name == var))
    cubelist = iris.cube.CubeList()
    for iloop in np.arange(1, max_iter):
        filename = pwd + siteid + "_" + perturb + "_paleo_" + str(iloop) + ".peat.nc"
        if os.path.exists(filename):
            raise ValueError("this function uses jules.load and not jules_xarray.load")
            cube = jules.load(filename, variable_cons)[0]
            cube = iris.util.squeeze(cube)
            data = xr.open_dataset(filename)
            year = [vv.dt.year.item() for vv in data["time"]]
            data.close()
            year_coord = iris.coords.AuxCoord(year, var_name="year", units="years")
            cube.add_aux_coord(year_coord, 0)
            iris.util.promote_aux_coord_to_dim_coord(cube, "year")
            cube.remove_coord("time")
            cube.coord("year").rename("time")
            cube = jules_process(cube, depth_coord=depth_coord)
            cubelist.append(cube)
    cube = cubelist.concatenate_cube()
    return cube


# ############################################################################
# #############################################################################
def sort_files_by_year(filenames, stime=-1, etime=-1):
    """
    this works for imogen files hopefully for others
    """
    yearno = list()
    for files in filenames:
        res = [i for i in files.split(".")]
        try:
            tmpyear = int("".join(filter(str.isdigit, res[-2])))
            if tmpyear > 50000:
                tmpyear = tmpyear - 50000
            yearno.append(tmpyear)
        except:
            continue
    sort_index = np.argsort(yearno)
    yearno = np.array([yearno[i] for i in sort_index])
    filenames = [filenames[i] for i in sort_index]
    if stime > 0 and etime > 0:
        ex_index = np.where((yearno < etime + 2) & (yearno > stime - 2))
        filenames = [filenames[i] for i in np.asarray(ex_index[0])]
    return filenames


# ############################################################################
# ############################################################################
def sort_jules_time(cubelist):
    raise ValueError("not required now I think")
    for ijk, cube in enumerate(cubelist):
        # get rid of dimensions of the order 1
        cubelist[ijk] = iris.util.squeeze(cube)
        # find timestep
        coord_names = [coord.name() for coord in cubelist[ijk].coords()]
        if "time" in coord_names:
            if len(cubelist[ijk].coord("time").points) > 1:
                difftime = (
                    cubelist[ijk].coord("time").points[1]
                    - cubelist[ijk].coord("time").points[0]
                )
                # make time middle of time period not end of time period
                cubelist[ijk].coord("time").points = (
                    cubelist[ijk].coord("time").points - difftime / 2.0
                )
                coord_names = [coord.name() for coord in cubelist[ijk].coords()]
                if not "year" in coord_names:
                    iris.coord_categorisation.add_year(cubelist[ijk], "time")

            # remove bounds
            cubelist[ijk].coord("time").bounds = None
            # sort longitude
            cubelist[ijk].coord("longitude").circular = True

    return cubelist


# ############################################################################
# ############################################################################
def check_for_peat(cube_cs, dz):
    """peat soil has at least 30% dry organic matter and a peat depth generally exceeding 40 cm
    Page, S. E. & Baird, A. J. Peatlands and global change: response and resilience. Annu. Rev. Environ. Resour. 41, 35–57 (2016).
    https://www.annualreviews.org/doi/10.1146/annurev-environ-110615-085520

    Peats contain more than 60% of organic matter (?by mass?) and exceed 50 centimetres in thickness.

    cover only ~2.84% of the Earths land surface,
        store 500 - 700 Gt (1 Gt=103 Mt) of soil C
    """
    mden = 1500  # Assumed mineral soil density (kg/m3)
    of = 0.15  # Threshold organic fraction (by mass) for peat vs non-peat
    # JULES parameters:
    litcden = 19.6  # Carbon density in litter (kg/m^3)
    soilcden = 118  # Carbon density in decomposed C pools (kg/m^3)
    cfrac = 0.56  # Fraction of C in organic material
    # dz includes the dz_extra

    # Calculate the volumetric fraction of the organic material
    # (need for next part of calculation).
    fom_vol_cube = (cube_cs[0] + cube_cs[1]) / litcden + (
        cube_cs[2] + cube_cs[3]
    ) / soilcden
    # qplt.pcolormesh(fom_vol_cube[0])
    # plt.show()

    fom_vol_cube.data = fom_vol_cube.data / dz
    fom_vol_cube.data[fom_vol_cube.data > 1.0] = 1.0
    # qplt.pcolormesh(fom_vol_cube[0]/0.05 - tmp[0])
    # plt.show()

    # Calculate the fraction of organic material by mass.
    fracorg = (
        cube_cs.collapsed(["scpool"], iris.analysis.SUM) / cfrac
    )  # kg/m2 organic material present
    denom = mden * (1 - fom_vol_cube) * dz + fracorg
    fom_mass_cube = fracorg / denom
    # print(fom_mass_cube)

    # condition for peat
    # print(fom_mass_cube > of/cfrac)
    # import iris.quickplot as qplt
    # import matplotlib.pyplot as plt
    # qplt.pcolormesh(fom_mass_cube[0], cmap="YlOrRd")
    fom_mass_cube.data[fom_mass_cube.data > of] = 1.0
    # print(fom_mass_cube)
    # qplt.pcolormesh(fom_mass_cube[2], cmap="YlOrRd")

    # plt.show()
    return fom_mass_cube
