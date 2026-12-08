"""
Figure S4: seasonal timing of the PFT biovolume in the community runs,
relative to each PFT's maximum (revision).

Columns are the salinity regimes (V0, V1, V2), rows the mean salinities 35,
70 and 105 ppt. Each panel shows, by day of year, the total biovolume of
each PFT divided by its own maximum (left axis), and one year of the
porewater salinity input (grey, right axis). Thin vertical lines mark the
bin of maximum biovolume (not for V0, where biovolume is nearly constant).

Total biovolume is averaged per 10-day bin of the year over years 5-10 and
then over the ten replicates (figure_data/seasonal_dynamics.csv, see
09_prepare_seasonal_data.py). Steps without plants count as 0 biovolume, as
in Figure 4.

Prints the day of year of each biovolume maximum.

Input:  figure_data/seasonal_dynamics.csv, model_input/salinity/
Output: figures/appendix/figS4_seasonal_timing.png
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import figure_config as config
from paths import FIGURE_DATA, FIGURES_APPENDIX, SALINITY_DIR

IN_CSV = FIGURE_DATA / "seasonal_dynamics.csv"
OUT_PNG = FIGURES_APPENDIX / "figS4_seasonal_timing.png"

SECONDS_PER_DAY = 86400
DAYS_PER_YEAR = 365

SALINITY_COLOR = "0.6"
SALINITY_LINEWIDTH = 0.7
MEAN_LINEWIDTH = 1.2
PEAK_LINEWIDTH = 0.6


# =============================================================================
# Data
# =============================================================================

def read_means():
    """
    Mean total biovolume over replicates per scenario, PFT and 10-day bin.
    day_of_year is the mean day of the output steps in a bin.
    """
    df = pd.read_csv(IN_CSV, usecols=["scenario", "pft", "replicate", "day_bin",
                                      "day_of_year", "total_volume"])
    means = (df.groupby(["scenario", "pft", "day_bin"])[["total_volume", "day_of_year"]]
             .mean().reset_index())
    return means


def peak_day(curve):
    """Day of year of the bin with the maximum mean biovolume."""
    return curve.loc[curve["total_volume"].idxmax(), "day_of_year"]


def read_salinity_year(salinity, variant):
    """First year of one salinity input file as day of year and salinity (ppt)."""
    df = pd.read_csv(SALINITY_DIR / f"{salinity}_{variant}.csv").iloc[:DAYS_PER_YEAR]
    # Columns: t_step (s) and two identical salinity columns (kg/kg).
    return df["t_step"] / SECONDS_PER_DAY, df.iloc[:, 1] * 1000.0


# =============================================================================
# Figure
# =============================================================================

def draw_salinity(ax, salinity, variant):
    """Salinity on a right-hand twin axis below the biovolume; returns the twin axis."""
    ax_sal = ax.twinx()
    if variant == "V0":
        ax_sal.axhline(salinity, color=SALINITY_COLOR, linewidth=SALINITY_LINEWIDTH)
    else:
        day, salinity_ppt = read_salinity_year(salinity, variant)
        ax_sal.plot(day, salinity_ppt, color=SALINITY_COLOR, linewidth=SALINITY_LINEWIDTH)
    ax_sal.set_ylim(0, 210)
    ax_sal.spines["right"].set_visible(True)
    # Biovolume curves in front of the salinity curve.
    ax.set_zorder(ax_sal.get_zorder() + 1)
    ax.patch.set_visible(False)
    return ax_sal


def main():
    config.apply_style()
    means = read_means()

    fig, axes = plt.subplots(
        nrows=len(config.SAL_DYN), ncols=len(config.VARIANT_LEVELS),
        figsize=config.figsize_mm(config.WIDTH_FULL_MM, 120),
        sharex=True, sharey=True,
    )

    for row, salinity in enumerate(config.SAL_DYN):
        for col, variant in enumerate(config.VARIANT_LEVELS):
            ax = axes[row, col]
            scenario = f"{salinity}_{variant}"
            ax_sal = draw_salinity(ax, salinity, variant)

            for pft in config.PFTS:
                color = config.pft_color_map[pft]
                curve = means[(means["scenario"] == scenario) & (means["pft"] == pft)]
                ax.plot(curve["day_of_year"], curve["total_volume"] / curve["total_volume"].max(),
                        color=color, linewidth=MEAN_LINEWIDTH)
                if variant != "V0":
                    ax.axvline(peak_day(curve), color=color, linewidth=PEAK_LINEWIDTH)

            ax.set_xlim(0, DAYS_PER_YEAR)
            ax.set_xticks(np.arange(0, 361, 90))
            ax.set_ylim(0, 1.05)
            if row == 0:
                ax.set_title(config.REGIME_LABELS[variant])

            # Salinity axis labelled in the right column only: axis label in the
            # middle row, and the mean salinity as a row label further right.
            if col < len(config.VARIANT_LEVELS) - 1:
                ax_sal.set_yticklabels([])
            else:
                if row == len(config.SAL_DYN) // 2:
                    ax_sal.set_ylabel("Porewater salinity (ppt)", rotation=270, va="bottom")
                ax_sal.annotate(f"{salinity} ppt", xy=(1, 0.5), xycoords="axes fraction",
                                xytext=(46, 0), textcoords="offset points",
                                rotation=270, ha="left", va="center")

    # x label below the middle column (fig.supxlabel would collide with the legend).
    axes[-1, len(config.VARIANT_LEVELS) // 2].set_xlabel("Day of year", fontsize="medium")
    fig.supylabel("Relative biovolume", fontsize="medium")

    handles = [
        Line2D([], [], color=config.pft_color_map[pft], linewidth=MEAN_LINEWIDTH,
               label=f"PFT {pft}")
        for pft in config.PFTS
    ] + [Line2D([], [], color=SALINITY_COLOR, linewidth=SALINITY_LINEWIDTH,
                label="Porewater salinity (right axis)")]
    fig.legend(handles=handles, loc="outside lower center", ncols=len(handles))

    config.save_figure(fig, OUT_PNG)
    plt.close(fig)

    dynamic = means[~means["scenario"].str.endswith("V0")]
    peaks = dynamic.loc[dynamic.groupby(["scenario", "pft"])["total_volume"].idxmax()]
    print("Day of year of the maximum mean biovolume (rows: scenario, columns: PFT):")
    print(peaks.pivot(index="scenario", columns="pft", values="day_of_year").round().to_string())


if __name__ == "__main__":
    main()
