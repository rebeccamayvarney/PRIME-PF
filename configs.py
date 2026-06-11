scen_configs = {
    "ssp126": {
        "color": "salmon",
        "title label": "(a) SSP1-2.6",
        "ylims": [-6, -2],
        "legend label": "SSP1-2.6",
    },
    "ssp534_over": {
        "color": "red",
        "title label": "(b) SSP5-3.4-OS",
        "ylims": [-11, -7],
        "legend label": "SSP5-3.4-OS",
    },
    "ssp534-over": {
        "color": "red",
        "title label": "(b) SSP5-3.4-OS",
        "ylims": [-11, -7],
        "legend label": "SSP5-3.4-OS",
    },
    "ssp245": {
        "color": "tab:red",
        "title label": "(c) SSP2-4.5",
        "ylims": [-16, 12],
        "legend label": "SSP2-4.5",
    },
    "ssp585": {
        "color": "darkred",
        "title label": "(d) SSP5-8.5",
        "ylims": [-16, -12],
        "legend label": "SSP5-8.5",
    },
}

jules_configs = {
    "pfch4": {"color": "tab:orange", "label": "JULES-pf", "ylims": [-12, -8]},
    "pfch4_fixedveg": {
        "color": "tab:green",
        "label": "JULES-pf-fixedveg",
        "ylims": [-18, -14],
    },
    "pfch4fire": {"color": "tab:red", "label": "JULES-pf-fire", "ylims": [-24, -20]},
    "es_ssp": {"color": "tab:blue", "label": "JULES-ES", "ylims": [-6, -2]},
}
var_configs = {
    "nep": {
        "abs": {
            "cmap": "BrBG",
            "levels": [-36, 36],
            "map_levels": [-0.3, 0.3],
            "cbar_style": "short",
        },
        "delta": {
            "cmap": "coolwarm",
            "levels": [-36, 36],
        },
        "cumulative": {"cmap": "PiYG", "levels": [-5, 5]},
    },
    "npp": {
        "abs": {
            "cmap": "YlGn",
            "levels": [0, 1200],
            "units": "g/m2/year",
            "map_levels": [0, 100],
        },
        "delta": {
            "cmap": "RdYlGn",
            "levels": [-100, 100],
        },
    },
    "rh": {
        "abs": {"cmap": "YlOrBr", "levels": [0, 1200], "map_levels": []},
        "delta": {
            "cmap": "PuOr_r",
            "levels": [-100, 100],
        },
    },
    "rh_label": {
        "abs": {
            "cmap": "YlOrBr",
            "levels": [0, 1200],
        },
        "delta": {
            "cmap": "PuOr_r",
            "levels": [-600, 600],
        },
    },
    "cSoil": {
        "abs": {
            "cmap": "YlOrBr",
            "levels": [0, 100],
        },
        "delta": {
            "cmap": "PuOr_r",
            "levels": [-2.5, 2.5],
        },
    },
    "cVeg": {
        "abs": {
            "cmap": "summer_r",
            "levels": [0, 10],
        },
        "delta": {
            "cmap": "PiYG",
            "levels": [-2.5, 2.5],
        },
    },
    "cum_nep": {
        "abs": {
            "cmap": "summer_r",
            "levels": [0, 10],
        },
        "delta": {"cmap": "PiYG", "levels": [-1, 1], "cbar_style": "short"},
    },
    "fFireAll": {
        "abs": {"cmap": "Reds_r", "levels": [-0.02, 0], "cbar_style": "short"},
        "delta": {
            "cmap": "bwr",
            "levels": [-0.000000001, 0.000000001],
        },
    },
}
scenarios = ["ssp585", "ssp534_over", "ssp126", "ssp245"]
runidall = ["pfch4", "pfch4_fixedveg", "es_ssp", "pfch4fire"]
percentiles = ["1.0", "0.99", "0.95", "0.75", "0.5", "0.25", "0.05", "0.01", "0.0"]
percentile_ids = [1015, 1251, 1294, 1469, 1523, 1669, 2037, 2236, 431]
percentile_50 = ["1469"]

colors = [
    (0.8441261828674842, 0.8440648271103739, 0.8671697332269007, 1.0),
    (0.7778120022402644, 0.8146074348971609, 0.8368566791403521, 1.0),
    (0.5814051811706246, 0.7073676660836352, 0.7788030619830446, 1.0),
    (0.37551009585935874, 0.42230264621483693, 0.7152975777771206, 1.0),
    (0.19258762762965004, 0.08293901494866161, 0.21469213966213557, 1.0),
    (0.6786518258059296, 0.31001693194691593, 0.3204103929020462, 1.0),
    (0.8015229755017643, 0.6444260678502748, 0.5425334474520588, 1.0),
    (0.8530909485112984, 0.7885467124658401, 0.7616402920002672, 1.0),
    (0.8733517136091627, 0.8309671525127262, 0.8374885100119709, 1.0),
]

percentile_configs = {
    0: {
        "color": (0.8441261828674842, 0.8440648271103739, 0.8671697332269007, 1.0),
        "z": 1,
    },
    0.01: {
        "color": (0.7778120022402644, 0.8146074348971609, 0.8368566791403521, 1.0),
        "z": 2,
    },
    0.05: {
        "color": (0.5814051811706246, 0.7073676660836352, 0.7788030619830446, 1.0),
        "z": 3,
    },
    0.25: {
        "color": (0.37551009585935874, 0.42230264621483693, 0.7152975777771206, 1.0),
        "z": 4,
    },
    0.5: {
        "color": (0.19258762762965004, 0.08293901494866161, 0.21469213966213557, 1.0),
        "z": 5,
    },
    0.75: {
        "color": (0.6786518258059296, 0.31001693194691593, 0.3204103929020462, 1.0),
        "z": 4,
    },
    0.95: {
        "color": (0.8015229755017643, 0.6444260678502748, 0.5425334474520588, 1.0),
        "z": 3,
    },
    0.99: {
        "color": (0.8530909485112984, 0.7885467124658401, 0.7616402920002672, 1.0),
        "z": 2,
    },
    1.0: {
        "color": (0.8733517136091627, 0.8309671525127262, 0.8374885100119709, 1.0),
        "z": 1,
    },
}

comp_configs = {
    "nep": {
        "card_name": "nbp",
        "card_varname": "nbp",
        "clims": [-1.5e-8, 1.5e-8],
        "cmap": "seismic",
        "unit_conv": True,
        "conv_factor": 360 * 24 * 60 * 60,
        "method": "area_total",
    },
    "cVeg": {
        "card_name": "cVeg",
        "card_varname": "cVeg",
        "clims": [0, 10],
        "cmap": "viridis",
        "unit_conv": False,
        "supp_val_label": "(a) Vegetation Carbon",
        "method": "area_total",
    },
    "cSoil": {
        "card_name": "cSoil",
        "card_varname": "cSoil",
        "clims": [0, 200],
        "cmap": "viridis",
        "unit_conv": False,
        "supp_val_label": "(b) Soil Carbon",
        "method": "area_total",
    },
    "rh": {
        "card_name": "rh",
        "card_varname": "rh",
        "clims": [0, 1.5e-8],
        "cmap": "viridis",
        "unit_conv": True,
        "conv_factor": 360 * 24 * 60 * 60,
        "supp_val_label": "(d) Heterotrophic Respiration",
        "method": "area_total",
    },
    "npp": {
        "card_name": "npp",
        "card_varname": "npp",
        "clims": [0, 1.5e-8],
        "cmap": "viridis",
        "unit_conv": True,
        "conv_factor": 360 * 24 * 60 * 60,
        "supp_val_label": "(c) Net Primary Productivity",
        "method": "area_total",
    },
    # "gpp": {
    #     "card_name": "gpp",
    #     "clims": [0, 1],
    #     "cmap": "viridis",
    #     "unit_conv": True,
    #     "conv_factor": 360 * 24 * 60 * 60,
    # },
    "cue": {
        "card_name": "mean_annual_cue",
        "card_varname": "cue",
        "clims": [0.3, 0.8],
        "cmap": "viridis",
        "unit_conv": False,
        "method": "area_weighted_mean",
    },
    "tau_soil": {
        "card_name": "mean_annual_MTT_som",
        "card_varname": "MTT_som",
        "clims": [0, 1000],
        "cmap": "viridis",
        "unit_conv": False,
        "method": "area_weighted_mean",
    },
    "tau_total": {
        "card_name": "mean_annual_MTT_total",
        "card_varname": "MTT_total",
        "clims": [0, 250],
        "cmap": "viridis",
        "unit_conv": False,
        "supp_val_label": "(f) Ecosytem Turnover Time",
        "method": "area_weighted_mean",
    },
    "fFireAll": {
        "card_name": "fFire",
        "card_varname": "fFire",
        "clims": [0, 1e-9],
        "cmap": "viridis",
        "unit_conv": True,
        "supp_val_label": "(e) Carbon flux from fire",
        "method": "area_total",
    },
    # "mean_annual_MTT_som": {"clims": [0, 1000], "cmap": "viridis", "unit_conv": False},
    # "mean_annual_cue": {"clims": [0.3, 0.8], "cmap": "viridis", "unit_conv": False},
}
