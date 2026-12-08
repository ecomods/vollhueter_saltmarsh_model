"""
Figure S5: seasonal course of resource limitation per PFT in the dynamic
community runs (revision).

Left block: seasonal regime (V1), right block: seasonal + tide (V2). Columns
are the mean salinities 35, 70 and 105 ppt, rows the PFTs. Each panel shows,
by day of year, the resource reduction due to

- belowground competition: 1 - f_reslim_bg,ZOI (blue),
- aboveground competition: 1 - f_reslim_ag (black),
- salt stress: 1 - f_reslim_bg,Forman (red),

and the share of the PFT's biovolume that is limited by light rather than
belowground resources (dashed grey). The background shows the predominantly
limiting resource: light (grey) if more than half of the biovolume is
light-limited, otherwise water (light blue). Bins in which the PFT's mean
total biovolume is below 0.01 m³ are left blank.

All values are first averaged over the ten replicates per 10-day bin of the
year (figure_data/seasonal_dynamics.csv, see 09_prepare_seasonal_data.py);
the resource reductions are calculated from these means.

Input:  figure_data/seasonal_dynamics.csv
Output: figures/appendix/figS5_resource_limitation.png
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import figure_config as config
from paths import FIGURE_DATA, FIGURES_APPENDIX

IN_CSV = FIGURE_DATA / "seasonal_dynamics.csv"
OUT_PNG = FIGURES_APPENDIX / "figS5_resource_limitation.png"

REGIMES = ["V1", "V2"]
DAYS_PER_YEAR = 365
BIN_DAYS = 10
# Labelled ticks every half year, unlabelled ticks at the quarters between.
DAY_TICKS = [0, 180, 360]
DAY_MINOR_TICKS = [90, 270]

# Thresholds (Supplementary Table S2).
LOW_VOLUME = 0.01  # m³; below this, a PFT counts as virtually absent
LIGHT_SHARE = 0.5  # light is the limiting resource above this share

# Line and background colours.
COLOR_BG_COMPETITION = "#3f72b8"
COLOR_AG_COMPETITION = "black"
COLOR_SALT = "#d9453b"
COLOR_LIGHT_SHARE = "0.65"
BACKGROUND_LIGHT = "#e6e6e6"
BACKGROUND_WATER = "#e1e9f4"
LINEWIDTH = 1.0


# =============================================================================
# Data
# =============================================================================

def read_means():
    """
    Mean over replicates per scenario, PFT and 10-day bin, with the resource
    reductions and the bin limits (day of year) for the background.
    """
    df = pd.read_csv(IN_CSV)
    df = df[df["regime"].isin(REGIMES)]
    value_cols = ["day_of_year", "total_volume", "f_reslim_bg_Forman",
                  "f_reslim_bg_ZOI", "f_reslim_ag", "light_limited_share"]
    means = (df.groupby(["salinity", "regime", "pft", "day_bin"])[value_cols]
             .mean().reset_index())

    # Resource reduction = 1 - resource limitation factor.
    means["reduction_bg_competition"] = 1 - means["f_reslim_bg_ZOI"]
    means["reduction_ag_competition"] = 1 - means["f_reslim_ag"]
    means["reduction_salt"] = 1 - means["f_reslim_bg_Forman"]

    # Bin limits; the last bin also contains day 360 and ends with the year.
    means["bin_start"] = means["day_bin"] * BIN_DAYS
    last_bin = means["day_bin"] == means["day_bin"].max()
    means["bin_end"] = np.where(last_bin, DAYS_PER_YEAR, means["bin_start"] + BIN_DAYS)
    return means


# =============================================================================
# Figure
# =============================================================================

def plot_panel(ax, data):
    """Background by limiting resource and the four curves of one PFT."""
    present = data[data["total_volume"] >= LOW_VOLUME]
    for _, row in present.iterrows():
        light_limited = row["light_limited_share"] > LIGHT_SHARE
        ax.axvspan(row["bin_start"], row["bin_end"], linewidth=0,
                   color=BACKGROUND_LIGHT if light_limited else BACKGROUND_WATER)

    # Curves are interrupted (NaN) where the PFT is virtually absent.
    curves = data.where(data["total_volume"] >= LOW_VOLUME)
    day = data["day_of_year"]
    ax.plot(day, curves["reduction_bg_competition"], color=COLOR_BG_COMPETITION,
            linewidth=LINEWIDTH)
    ax.plot(day, curves["reduction_ag_competition"], color=COLOR_AG_COMPETITION,
            linewidth=LINEWIDTH)
    ax.plot(day, curves["reduction_salt"], color=COLOR_SALT, linewidth=LINEWIDTH)
    ax.plot(day, curves["light_limited_share"], color=COLOR_LIGHT_SHARE,
            linewidth=LINEWIDTH, linestyle="--")

    # Threshold between light and water limitation.
    ax.axhline(LIGHT_SHARE, color="0.5", linewidth=0.4, linestyle=":")


def main():
    config.apply_style()
    means = read_means()

    fig = plt.figure(figsize=config.figsize_mm(config.WIDTH_FULL_MM, 110))
    # One subfigure per regime, each with a row per PFT and a column per salinity.
    subfigs = fig.subfigures(nrows=1, ncols=len(REGIMES), wspace=0.03)

    for subfig, regime in zip(subfigs, REGIMES):
        axes = subfig.subplots(nrows=len(config.PFTS), ncols=len(config.SAL_DYN),
                               sharex=True, sharey=True)
        subfig.suptitle(config.REGIME_LABELS[regime], fontsize="medium")

        for col, salinity in enumerate(config.SAL_DYN):
            for row, pft in enumerate(config.PFTS):
                ax = axes[row, col]
                data = means[(means["regime"] == regime) & (means["salinity"] == salinity)
                             & (means["pft"] == pft)]
                plot_panel(ax, data)

                ax.set_xlim(0, DAYS_PER_YEAR)
                ax.set_ylim(0, 1.02)
                ax.set_xticks(DAY_TICKS)
                ax.set_xticks(DAY_MINOR_TICKS, minor=True)
                if row == 0:
                    ax.set_title(f"{salinity} ppt")
                # PFT as a row label at the right edge.
                if col == len(config.SAL_DYN) - 1:
                    ax.yaxis.set_label_position("right")
                    ax.set_ylabel(f"PFT {pft}", rotation=270, va="bottom")

        subfig.supxlabel("Day of year", fontsize="medium")

    subfigs[0].supylabel("Resource reduction / biovolume fraction", fontsize="medium")

    handles = [
        Line2D([], [], color=COLOR_BG_COMPETITION, linewidth=LINEWIDTH,
               label="Belowground competition"),
        Line2D([], [], color=COLOR_AG_COMPETITION, linewidth=LINEWIDTH,
               label="Aboveground competition"),
        Line2D([], [], color=COLOR_SALT, linewidth=LINEWIDTH, label="Salt stress"),
        Line2D([], [], color=COLOR_LIGHT_SHARE, linewidth=LINEWIDTH, linestyle="--",
               label="Fraction light-limited"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncols=len(handles))

    config.save_figure(fig, OUT_PNG)
    plt.close(fig)


if __name__ == "__main__":
    main()
