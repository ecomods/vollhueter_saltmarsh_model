"""
Seasonal course of salinity effect, limitation, competition, growth and
demography per PFT (revision).

Explores why the PFTs peak at different times of the year (see
09_seasonal_timing.py). For each community scenario, one figure with a
column per PFT and a row per variable, by day of year (labels use model
output names; the three resource factors use the supervisor's names):

1. Σ volume: total biovolume of the PFT (m³); grey, right axis: porewater
   salinity input (ppt)
2. n plants: number of plants of the PFT
3. f_reslim_bg,Forman: belowground resource factor caused by salinity
   (0-1, 1: no effect), from the daily salinity input and the PFT's Forman
   response
4. f_reslim_bg,ZOI: belowground root competition factor (SymmetricZOI,
   1: no competition). pyMANGA outputs only belowground_resources, the
   product of both belowground factors, so it is divided by the Forman
   factor at the plant's salinity
5. f_reslim_ag: light competition factor (AsymmetricZOI output
   aboveground_resources), share of the crown area where the plant is the
   tallest (1: not shaded)
6. res_ag < res_bg: share of the PFT's biovolume in plants whose growth is
   limited by aboveground (light) rather than belowground resources
7. Σ grow / Σ volume: relative net growth of the PFT (per day); negative
   means the PFT shrinks
8. deaths: plants that disappeared since the previous output step (per 10
   days)

Rows 4-6 are weighted by plant volume, because a plain mean over plants is
dominated by the many small recruits, which are nearly always shaded.

Per output step, rows 1-2 are summed or counted over the plants of a PFT
(0 without plants), rows 4-7 are ratios of sums (no value without plants),
row 8 is counted from the plant IDs of consecutive output steps. These rows
use 10-day bins of the year, averaged over years 5-10 of each replicate
(thin lines) and then over the 10 replicates (thick line), as in
09_seasonal_timing.py. Row 3 is daily and has no replicates.
Thin vertical lines mark the bin of maximum mean biovolume (not for V0).
Seedlings younger than 10 days are excluded; plants that appear and die
between two output steps are not seen.

Input:  model_output/community/, model_input/salinity/, model_input/species/
Output: figures/review/seasonal_mechanisms_<salinity>_<regime>.png
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import figure_config as config
import figure_utils as utils
from paths import FIGURES, SALINITY_DIR

OUT_DIR = FIGURES / "review"

SECONDS_PER_DAY = 86400
DAYS_PER_YEAR = 365
BIN_DAYS = 10
# Day of year 360 has no partner day; it joins the bin of days 350 and 355.
LAST_BIN = 35

SALINITY_COLOR = "0.6"
LINEWIDTH = 1.2
REPLICATE_LINEWIDTH = 0.4
REPLICATE_ALPHA = 0.35
PEAK_LINEWIDTH = 0.6

ROWS = [
    ("total_volume", "Σ volume"),
    ("num_plants", "n plants"),
    ("f_sal", "f_reslim_bg,Forman"),
    ("bg_competition_vol", "f_reslim_bg,ZOI\nper volume"),
    ("aboveground_resources_vol", "f_reslim_ag\nper volume"),
    ("light_limited_vol", "res_ag < res_bg\nper volume"),
    ("relative_growth", "Σ grow /\nΣ volume"),
    ("deaths", "deaths"),
]
UNIT_INTERVAL_ROWS = [
    "f_sal", "bg_competition_vol", "aboveground_resources_vol", "light_limited_vol",
]


# =============================================================================
# Data
# =============================================================================

def load_community():
    """Cleaned plant rows of V0 (static runs at 35, 70, 105 ppt), V1 and V2."""
    static = utils.load_static_community()
    v0 = static[static["salinity"].isin(config.SAL_DYN)].copy()
    v0["variant"] = "V0"
    v0["version"] = v0["salinity"].astype(str) + "_V0"
    df = pd.concat([v0, utils.load_dynamic_community()], ignore_index=True)
    # belowground_resources is the product of the salinity factor and the
    # root competition factor (pyMANGA Merge of FixedSalinity and SymmetricZOI).
    plant_f_sal = pd.Series(np.nan, index=df.index)
    for pft in config.PFTS:
        rows = df["pft"] == pft
        plant_f_sal[rows] = salinity_factor(df.loc[rows, "plant_salinity"] * 1000.0, pft)
    df["bg_competition"] = df["belowground_resources"] / plant_f_sal.where(plant_f_sal > 0)

    # Products with volume, for volume-weighted means per PFT.
    df["light_limited_x_volume"] = (df["res_ag"] < df["res_bg"]) * df["volume"]
    df["aboveground_resources_x_volume"] = df["aboveground_resources"] * df["volume"]
    df["bg_competition_x_volume"] = df["bg_competition"] * df["volume"]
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


def per_step_table(df, versions):
    """One row per scenario, PFT, replicate and output step."""
    per_step = df.groupby(["version", "pft", "n", "time"]).agg(
        total_volume=("volume", "sum"),
        num_plants=("volume", "size"),
        aboveground_resources_x_volume=("aboveground_resources_x_volume", "sum"),
        light_limited_x_volume=("light_limited_x_volume", "sum"),
        bg_competition_x_volume=("bg_competition_x_volume", "sum"),
        grow=("grow", "sum"),
    )
    per_step = utils.fill_missing_steps(per_step, {"version": versions, "pft": config.PFTS})
    # Ratios of sums over the PFT's plants; no value without plants.
    volume = per_step["total_volume"].where(per_step["total_volume"] > 0)
    per_step["relative_growth"] = per_step["grow"] / volume
    per_step["light_limited_vol"] = per_step["light_limited_x_volume"] / volume
    per_step["aboveground_resources_vol"] = per_step["aboveground_resources_x_volume"] / volume
    per_step["bg_competition_vol"] = per_step["bg_competition_x_volume"] / volume
    per_step = per_step.drop(columns=[
        "grow", "light_limited_x_volume", "aboveground_resources_x_volume",
        "bg_competition_x_volume",
    ])
    per_step = per_step.reset_index().merge(
        deaths(df), on=["version", "pft", "n", "time"], how="left",
    )
    # The first output step has no previous step to compare with.
    per_step["deaths"] = per_step["deaths"].fillna(0.0)
    per_step.loc[per_step["time"] == min(utils.output_times()), "deaths"] = np.nan
    return per_step


def day_of_year_means(per_step):
    """
    Mean per 10-day bin of the year over the years of each replicate
    (replicate curves), and their mean over replicates (mean curves).
    """
    day = (per_step["time"] / SECONDS_PER_DAY).round().astype(int)
    per_step["day_of_year"] = day % DAYS_PER_YEAR
    per_step["day_bin"] = np.minimum(per_step["day_of_year"] // BIN_DAYS, LAST_BIN)
    value_cols = per_step.columns.difference(
        ["version", "pft", "n", "time", "day_bin"]
    )
    replicates = per_step.groupby(["version", "pft", "n", "day_bin"])[list(value_cols)].mean()
    means = replicates.groupby(["version", "pft", "day_bin"]).mean().reset_index()
    return replicates.reset_index(), means


def salinity_year(salinity, variant):
    """Daily porewater salinity (ppt) over the first year of the input."""
    if variant == "V0":
        return np.arange(DAYS_PER_YEAR), np.full(DAYS_PER_YEAR, float(salinity))
    df = pd.read_csv(SALINITY_DIR / f"{salinity}_{variant}.csv").iloc[:DAYS_PER_YEAR]
    # Columns: t_step (s) and two identical salinity columns (kg/kg).
    return df["t_step"] / SECONDS_PER_DAY, df.iloc[:, 1] * 1000.0


def salinity_factor(salinity_ppt, pft):
    """f_sal of one PFT: the Forman response used by pyMANGA's FixedSalinity."""
    params = utils.load_species_parameters(pft)
    return utils.forman_response(salinity_ppt, params["salt_effect_ui"], params["salt_effect_d"])


# =============================================================================
# Figure
# =============================================================================

def plot_scenario(replicates, means, salinity, variant):
    version = f"{salinity}_{variant}"
    day, salinity_ppt = salinity_year(salinity, variant)
    fig, axes = plt.subplots(
        nrows=len(ROWS), ncols=len(config.PFTS),
        figsize=config.figsize_mm(config.WIDTH_FULL_MM, 225),
        sharex=True,
    )
    for col, pft in enumerate(config.PFTS):
        color = config.pft_color_map[pft]
        data = means[(means["version"] == version) & (means["pft"] == pft)]
        reps = replicates[(replicates["version"] == version) & (replicates["pft"] == pft)]
        peak = None
        if variant != "V0":
            peak = data.loc[data["total_volume"].idxmax(), "day_of_year"]

        for row, (key, label) in enumerate(ROWS):
            ax = axes[row, col]
            if key == "f_sal":
                ax.plot(day, salinity_factor(salinity_ppt, pft), color=color, linewidth=LINEWIDTH)
            else:
                for _, rep in reps.groupby("n"):
                    ax.plot(rep["day_of_year"], rep[key], color=color,
                            linewidth=REPLICATE_LINEWIDTH, alpha=REPLICATE_ALPHA)
                ax.plot(data["day_of_year"], data[key], color=color, linewidth=LINEWIDTH)

            if key == "total_volume":
                # Salinity input on a right-hand axis, below the biovolume.
                ax_sal = ax.twinx()
                ax_sal.plot(day, salinity_ppt, color=SALINITY_COLOR, linewidth=0.7)
                ax_sal.set_ylim(0, 210)
                ax_sal.spines["right"].set_visible(True)
                ax.set_zorder(ax_sal.get_zorder() + 1)
                ax.patch.set_visible(False)
                if col < len(config.PFTS) - 1:
                    ax_sal.set_yticklabels([])

            if key in UNIT_INTERVAL_ROWS:
                ax.set_ylim(0, 1.05)
            elif key == "relative_growth":
                ax.axhline(0, color=SALINITY_COLOR, linewidth=0.5)
            else:
                ax.set_ylim(bottom=0)
            if peak is not None:
                ax.axvline(peak, color=color, linewidth=PEAK_LINEWIDTH)
            ax.set_xlim(0, DAYS_PER_YEAR)
            ax.set_xticks(np.arange(0, 361, 90))
            if col == 0:
                ax.set_ylabel(label)
            if row == 0:
                ax.set_title(f"PFT {pft}")

    fig.supxlabel("Day of year", fontsize="medium")
    fig.suptitle(f"{salinity} ppt, {config.REGIME_LABELS[variant]}; "
                 "grey in top row: salinity (ppt, right axis)", fontsize="medium")
    config.save_figure(fig, OUT_DIR / f"seasonal_mechanisms_{version}.png")
    plt.close(fig)


def main():
    config.apply_style()
    versions = [f"{sal}_{var}" for sal in config.SAL_DYN for var in config.VARIANT_LEVELS]
    replicates, means = day_of_year_means(per_step_table(load_community(), versions))

    for salinity in config.SAL_DYN:
        for variant in config.VARIANT_LEVELS:
            plot_scenario(replicates, means, salinity, variant)


if __name__ == "__main__":
    main()
