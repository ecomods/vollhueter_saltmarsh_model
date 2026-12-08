"""
Prepare the table for the seasonal Figures 5, S4 and S5
(10_figS4_seasonal_timing.py, 11_figS5_resource_limitation.py,
12_fig5_limitation_phases.py).

Reads the community runs (V0: static runs at 35, 70 and 105 ppt; V1 and V2:
dynamic runs) and writes one row per scenario, PFT, replicate and 10-day bin
of the year. Output steps are every 10 days; since a year has 365 days, they
fall on day of year 0, 10, ... in one year and 5, 15, ... in the next, so
pairs of neighbouring days are combined into 10-day bins that contain all
years. Each value is the mean over the output steps of a bin in years 5-10.

To add a variable: add its per-plant value in add_plant_variables(), its
aggregation per output step in per_step_table(), and describe the column in
figure_data/README.md. All numeric columns are averaged into the bins
automatically.

Input:  model_output/community/, model_input/salinity/, model_input/species/
Output: figure_data/seasonal_dynamics.csv
"""

import numpy as np
import pandas as pd

import figure_config as config
import figure_utils as utils
from paths import FIGURE_DATA, SALINITY_DIR

OUT_CSV = FIGURE_DATA / "seasonal_dynamics.csv"

SECONDS_PER_DAY = 86400
DAYS_PER_YEAR = 365
BIN_DAYS = 10
# Day of year 360 has no partner day; it joins the bin of days 350 and 355.
LAST_BIN = 35

SCENARIOS = [f"{sal}_{var}" for sal in config.SAL_DYN for var in config.VARIANT_LEVELS]


# =============================================================================
# Salinity
# =============================================================================

def salinity_year(salinity, variant):
    """Porewater salinity (ppt) for each day of the year 0-364."""
    if variant == "V0":
        return np.full(DAYS_PER_YEAR, float(salinity))
    df = pd.read_csv(SALINITY_DIR / f"{salinity}_{variant}.csv").iloc[:DAYS_PER_YEAR]
    # Columns: t_step (s) and two identical salinity columns (kg/kg).
    return df.iloc[:, 1].to_numpy() * 1000.0


def salinity_factor(salinity_ppt, pft):
    """f_reslim_bg,Forman: the Forman response used by pyMANGA's FixedSalinity."""
    params = utils.load_species_parameters(pft)
    return utils.forman_response(salinity_ppt, params["salt_effect_ui"], params["salt_effect_d"])


# =============================================================================
# Plant data
# =============================================================================

def load_community():
    """Cleaned plant rows (seedlings removed) of V0, V1 and V2."""
    static = utils.load_static_community()
    v0 = static[static["salinity"].isin(config.SAL_DYN)].copy()
    v0["variant"] = "V0"
    v0["version"] = v0["salinity"].astype(str) + "_V0"
    return pd.concat([v0, utils.load_dynamic_community()], ignore_index=True)


def add_plant_variables(df):
    """Per-plant values, and their products with volume for volume-weighted means."""
    # belowground_resources is the product of the salinity factor and the root
    # competition factor (pyMANGA Merge of FixedSalinity and SymmetricZOI).
    f_forman = pd.Series(np.nan, index=df.index)
    for pft in config.PFTS:
        rows = df["pft"] == pft
        f_forman[rows] = salinity_factor(df.loc[rows, "plant_salinity"] * 1000.0, pft)
    df["f_reslim_bg_ZOI"] = df["belowground_resources"] / f_forman.where(f_forman > 0)
    df["f_reslim_ag"] = df["aboveground_resources"]
    df["light_limited"] = (df["res_ag"] < df["res_bg"]).astype(float)

    for col in ["f_reslim_bg_ZOI", "f_reslim_ag", "belowground_resources", "light_limited"]:
        df[f"{col}_x_volume"] = df[col] * df["volume"]
    return df


def deaths(df):
    """Plants that disappeared since the previous output step, per run and PFT."""
    times = np.array(utils.output_times())
    previous = dict(zip(times[1:], times[:-1]))
    records = []
    for (version, pft, n), group in df.groupby(["version", "pft", "n"]):
        plants = group.groupby("time")["plant"].apply(set)
        for time, prev in previous.items():
            gone = plants.get(prev, set()) - plants.get(time, set())
            records.append((version, pft, n, time, len(gone)))
    return pd.DataFrame(records, columns=["version", "pft", "n", "time", "deaths"])


def per_step_table(df):
    """One row per scenario, PFT, replicate and output step."""
    per_step = df.groupby(["version", "pft", "n", "time"]).agg(
        total_volume=("volume", "sum"),
        num_plants=("volume", "size"),
        grow=("grow", "sum"),
        f_reslim_bg_ZOI_x_volume=("f_reslim_bg_ZOI_x_volume", "sum"),
        f_reslim_ag_x_volume=("f_reslim_ag_x_volume", "sum"),
        belowground_resources_x_volume=("belowground_resources_x_volume", "sum"),
        light_limited_x_volume=("light_limited_x_volume", "sum"),
    )
    # Steps without plants: 0 biovolume and 0 plants, no value for the ratios.
    per_step = utils.fill_missing_steps(per_step, {"version": SCENARIOS, "pft": config.PFTS})
    per_step = per_step.rename(columns={"num_plants": "n_plants"})
    volume = per_step["total_volume"].where(per_step["total_volume"] > 0)
    per_step["f_reslim_bg_ZOI"] = per_step["f_reslim_bg_ZOI_x_volume"] / volume
    per_step["f_reslim_ag"] = per_step["f_reslim_ag_x_volume"] / volume
    per_step["belowground_resources"] = per_step["belowground_resources_x_volume"] / volume
    per_step["light_limited_share"] = per_step["light_limited_x_volume"] / volume
    per_step["relative_growth"] = per_step["grow"] / volume
    per_step = per_step.drop(columns=[c for c in per_step.columns if c.endswith("_x_volume")]
                             + ["grow"])
    per_step = per_step.reset_index().merge(deaths(df), on=["version", "pft", "n", "time"],
                                            how="left")
    # The first output step has no previous step to compare with.
    per_step["deaths"] = per_step["deaths"].fillna(0.0)
    per_step.loc[per_step["time"] == min(utils.output_times()), "deaths"] = np.nan
    return per_step


def add_salinity(per_step):
    """Porewater salinity and f_reslim_bg,Forman on each output day."""
    day = (per_step["time"] / SECONDS_PER_DAY).round().astype(int)
    per_step["day_of_year"] = day % DAYS_PER_YEAR
    per_step["salinity_ppt"] = np.nan
    per_step["f_reslim_bg_Forman"] = np.nan
    for version in SCENARIOS:
        salinity, variant = version.split("_")
        year = salinity_year(int(salinity), variant)
        rows = per_step["version"] == version
        per_step.loc[rows, "salinity_ppt"] = year[per_step.loc[rows, "day_of_year"]]
        for pft in config.PFTS:
            pft_rows = rows & (per_step["pft"] == pft)
            per_step.loc[pft_rows, "f_reslim_bg_Forman"] = salinity_factor(
                per_step.loc[pft_rows, "salinity_ppt"], pft)
    return per_step


def bin_by_day_of_year(per_step):
    """Mean of each column per 10-day bin of the year, for each replicate."""
    per_step["day_bin"] = np.minimum(per_step["day_of_year"] // BIN_DAYS, LAST_BIN)
    value_cols = per_step.columns.difference(["version", "pft", "n", "time", "day_bin"])
    binned = (per_step.groupby(["version", "pft", "n", "day_bin"])[list(value_cols)]
              .mean().reset_index())
    binned = binned.rename(columns={"version": "scenario", "n": "replicate"})
    binned[["salinity", "regime"]] = binned["scenario"].str.split("_", expand=True)
    binned["salinity"] = binned["salinity"].astype(int)
    binned["scenario"] = pd.Categorical(binned["scenario"], categories=SCENARIOS, ordered=True)
    columns = [
        "scenario", "salinity", "regime", "pft", "replicate", "day_bin", "day_of_year",
        "salinity_ppt", "total_volume", "n_plants", "f_reslim_bg_Forman", "f_reslim_bg_ZOI",
        "f_reslim_ag", "belowground_resources", "light_limited_share", "relative_growth",
        "deaths",
    ]
    return binned.sort_values(["scenario", "pft", "replicate", "day_bin"])[columns]


def main():
    df = add_plant_variables(load_community())
    table = bin_by_day_of_year(add_salinity(per_step_table(df)))
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT_CSV, index=False)
    print(f"Saved: {OUT_CSV} ({len(table)} rows)")


if __name__ == "__main__":
    main()
