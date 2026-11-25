"""
Seasonal course of salinity effect, limitation, competition, growth and
demography per PFT (revision).

Explores why the PFTs peak at different times of the year (see
10_seasonal_timing.py). For each community scenario, one figure with a
column per PFT and a row per variable, by day of year (labels use model
output names; the three resource factors use the supervisor's names):

1. Σ volume: total biovolume of the PFT (m³); grey, right axis: porewater
   salinity input (ppt)
2. n plants: number of plants of the PFT
3. f_reslim_bg,Forman: belowground resource factor caused by salinity
   (0-1, 1: no effect), from the daily salinity input and the PFT's Forman
   response
4. f_reslim_bg,ZOI: belowground root competition factor (SymmetricZOI,
   1: no competition)
5. f_reslim_ag: light competition factor (aboveground_resources), share of
   the crown area where the plant is the tallest (1: not shaded)
6. res_ag < res_bg: share of the PFT's biovolume in plants whose growth is
   limited by aboveground (light) rather than belowground resources
7. Σ grow / Σ volume: relative net growth of the PFT (per day); negative
   means the PFT shrinks
8. deaths: plants that disappeared since the previous output step (per 10
   days)

Rows 1-2 and 4-8 come from figure_data/seasonal_dynamics.csv (see
09_prepare_seasonal_data.py and figure_data/README.md): thin lines are the
replicates, the thick line is their mean. Row 3 is calculated daily from the
salinity input and has no replicates. Thin vertical lines mark the bin of
maximum mean biovolume (not for V0).

Input:  figure_data/seasonal_dynamics.csv, model_input/salinity/,
        model_input/species/
Output: figures/review/seasonal_mechanisms_<salinity>_<regime>.png
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import figure_config as config
import figure_utils as utils
from paths import FIGURE_DATA, FIGURES, SALINITY_DIR

IN_CSV = FIGURE_DATA / "seasonal_dynamics.csv"
OUT_DIR = FIGURES / "review"

SECONDS_PER_DAY = 86400
DAYS_PER_YEAR = 365

SALINITY_COLOR = "0.6"
LINEWIDTH = 1.2
REPLICATE_LINEWIDTH = 0.4
REPLICATE_ALPHA = 0.35
PEAK_LINEWIDTH = 0.6

ROWS = [
    ("total_volume", "Σ volume"),
    ("n_plants", "n plants"),
    ("f_sal", "f_reslim_bg,Forman"),
    ("f_reslim_bg_ZOI", "f_reslim_bg,ZOI\nper volume"),
    ("f_reslim_ag", "f_reslim_ag\nper volume"),
    ("light_limited_share", "res_ag < res_bg\nper volume"),
    ("relative_growth", "Σ grow /\nΣ volume"),
    ("deaths", "deaths"),
]
UNIT_INTERVAL_ROWS = ["f_sal", "f_reslim_bg_ZOI", "f_reslim_ag", "light_limited_share"]


# =============================================================================
# Data
# =============================================================================

def read_table():
    """Replicate curves from the CSV and their mean over replicates."""
    # round_trip reads every value back exactly as written.
    replicates = pd.read_csv(IN_CSV, float_precision="round_trip")
    value_cols = ["day_of_year"] + [key for key, _ in ROWS if key != "f_sal"]
    means = (replicates.groupby(["scenario", "pft", "day_bin"])[value_cols]
             .mean().reset_index())
    return replicates, means


def salinity_year(salinity, variant):
    """Daily porewater salinity (ppt) over the first year of the input."""
    if variant == "V0":
        return np.arange(DAYS_PER_YEAR), np.full(DAYS_PER_YEAR, float(salinity))
    df = pd.read_csv(SALINITY_DIR / f"{salinity}_{variant}.csv").iloc[:DAYS_PER_YEAR]
    # Columns: t_step (s) and two identical salinity columns (kg/kg).
    return df["t_step"] / SECONDS_PER_DAY, df.iloc[:, 1] * 1000.0


def salinity_factor(salinity_ppt, pft):
    """f_reslim_bg,Forman: the Forman response used by pyMANGA's FixedSalinity."""
    params = utils.load_species_parameters(pft)
    return utils.forman_response(salinity_ppt, params["salt_effect_ui"], params["salt_effect_d"])


# =============================================================================
# Figure
# =============================================================================

def plot_scenario(replicates, means, salinity, variant):
    scenario = f"{salinity}_{variant}"
    day, salinity_ppt = salinity_year(salinity, variant)
    fig, axes = plt.subplots(
        nrows=len(ROWS), ncols=len(config.PFTS),
        figsize=config.figsize_mm(config.WIDTH_FULL_MM, 225),
        sharex=True,
    )
    for col, pft in enumerate(config.PFTS):
        color = config.pft_color_map[pft]
        data = means[(means["scenario"] == scenario) & (means["pft"] == pft)]
        reps = replicates[(replicates["scenario"] == scenario) & (replicates["pft"] == pft)]
        peak = None
        if variant != "V0":
            peak = data.loc[data["total_volume"].idxmax(), "day_of_year"]

        for row, (key, label) in enumerate(ROWS):
            ax = axes[row, col]
            if key == "f_sal":
                ax.plot(day, salinity_factor(salinity_ppt, pft), color=color, linewidth=LINEWIDTH)
            else:
                for _, rep in reps.groupby("replicate"):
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
    config.save_figure(fig, OUT_DIR / f"seasonal_mechanisms_{scenario}.png")
    plt.close(fig)


def main():
    config.apply_style()
    replicates, means = read_table()
    for salinity in config.SAL_DYN:
        for variant in config.VARIANT_LEVELS:
            plot_scenario(replicates, means, salinity, variant)


if __name__ == "__main__":
    main()
