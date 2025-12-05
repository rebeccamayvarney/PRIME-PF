import iris

region = "reccap2"  # "reccap2" or "tundra" or "boreal"
max_year = 2300
min_year = 1950
max_temp = 8
year_constraint = iris.Constraint(year=lambda cell: min_year <= cell <= max_year)


def get_ts(
    var,
    scen,
    percentile,
    runid,
    region="reccap2",
    ensmean=False,
    x_var="gmt",
    end_year=2310,
):
    cubelist = iris.load(
        "./output/" + runid + "_" + region + "_" + str(percentile) + "_" + scen + ".nc"
    )
    var_cube = cubelist.extract_cube(iris.Constraint(name=var))
    var_cube = var_cube.extract(year_constraint)
    if ensmean:
        var_cube = var_cube.collapsed("realization", iris.analysis.MEAN)
    if x_var == "gmt":
        x_cube = cubelist.extract_cube(iris.Constraint(name="gmt"))
        x_cube = x_cube.extract(year_constraint)
    elif x_var == "year":
        x_cube = var_cube.coord("year")
    return var_cube, x_cube


def plot_all_models(
    jules,
    model_ids,
    var_cube,
    x_cube,
    ax,
    x_var,
    colour="blue",
    label="LABEL",
    z=0,
    negative=False,
):
    if negative:
        for i in model_ids:
            i_constraint = iris.Constraint(realization=i)
            var_cube_i = var_cube.extract(i_constraint)
            if x_var == "gmt" and i == 1:
                ax.plot(
                    x_cube.data,
                    0 - var_cube_i.data,
                    color=colour,
                    label=label,
                    zorder=z,
                )
            elif x_var == "gmt" and i > 1:
                ax.plot(x_cube.data, 0 - var_cube_i.data, color=colour, zorder=z)
            elif x_var == "year" and i == 1:
                ax.plot(
                    x_cube.points,
                    0 - var_cube_i.data,
                    color=colour,
                    label=label,
                    zorder=z,
                )
            elif x_var == "year" and i > 1:
                ax.plot(x_cube.points, 0 - var_cube_i.data, color=colour, zorder=z)
    else:
        for i in model_ids:
            i_constraint = iris.Constraint(realization=i)
            var_cube_i = var_cube.extract(i_constraint)
            if x_var == "gmt" and i == 26:
                ax.plot(
                    x_cube.data, var_cube_i.data, color=colour, label=label, zorder=z
                )
            elif x_var == "gmt" and i < 26:
                ax.plot(x_cube.data, var_cube_i.data, color=colour, zorder=z)
            elif x_var == "year" and i == 26:
                ax.plot(
                    x_cube.points, var_cube_i.data, color=colour, label=label, zorder=z
                )
            elif x_var == "year" and i < 26:
                ax.plot(x_cube.points, var_cube_i.data, color=colour, zorder=z)


def get_ids(model, scenario, p):
    new_model_ids = [1, 2, 6, 5, 7, 8, 10, 12, 15, 16, 17, 19, 20, 21, 22, 23, 24, 26]
    pfch4_ssp126_0p01_ids = [
        2,
        6,
        5,
        7,
        8,
        10,
        12,
        15,
        16,
        17,
        19,
        20,
        21,
        22,
        23,
        24,
        26,
    ]
    pfch4_ssp126_0p75_ids = [
        1,
        6,
        5,
        7,
        8,
        10,
        12,
        15,
        16,
        17,
        19,
        20,
        21,
        22,
        23,
        24,
        26,
    ]
    pfch4_ssp126_1p0_ids = [
        1,
        6,
        5,
        7,
        8,
        10,
        12,
        15,
        16,
        17,
        19,
        20,
        21,
        22,
        23,
        24,
        26,
    ]
    pfch4_ssp245_0p25_ids = [
        1,
        6,
        5,
        7,
        8,
        10,
        12,
        15,
        16,
        17,
        19,
        20,
        21,
        22,
        23,
        24,
        26,
    ]
    pfch4_ssp534_0p05_ids = [1, 6, 5, 7, 8, 10, 15, 16, 17, 19, 20, 21, 22, 23, 24, 26]
    pfch4_ssp534_0p5_ids = [
        1,
        2,
        6,
        5,
        7,
        10,
        12,
        15,
        16,
        17,
        19,
        20,
        21,
        22,
        23,
        24,
        26,
    ]
    pfch4_ssp534_0p25_ids = [
        1,
        2,
        6,
        5,
        7,
        8,
        10,
        12,
        15,
        16,
        17,
        19,
        20,
        21,
        22,
        23,
        24,
    ]
    pfch4_ssp585_0p05_ids = [
        1,
        2,
        6,
        5,
        7,
        8,
        10,
        15,
        16,
        17,
        19,
        20,
        21,
        22,
        23,
        24,
        26,
    ]
    old_model_ids = range(1, 18)
    if model == "es_ssp":
        model_ids = old_model_ids
    elif model == "pfch4" and scenario == "ssp126" and p == "0.01":
        model_ids = pfch4_ssp126_0p01_ids
    elif model == "pfch4" and scenario == "ssp126" and p == "0.75":
        model_ids = pfch4_ssp126_0p75_ids
    elif model == "pfch4" and scenario == "ssp126" and p == "1.0":
        model_ids = pfch4_ssp126_1p0_ids
    elif model == "pfch4" and scenario == "ssp534_over" and p == "0.05":
        model_ids = pfch4_ssp534_0p05_ids
    elif model == "pfch4" and scenario == "ssp534_over" and p == "0.5":
        model_ids = pfch4_ssp534_0p5_ids
    elif model == "pfch4" and scenario == "ssp534_over" and p == "0.25":
        model_ids = pfch4_ssp534_0p25_ids
    elif model == "pfch4" and scenario == "ssp585" and p == "0.05":
        model_ids = pfch4_ssp585_0p05_ids
    elif model == "pfch4" and scenario == "ssp245" and p == "0.25":
        model_ids = pfch4_ssp245_0p25_ids
    else:
        model_ids = new_model_ids
    return model_ids
