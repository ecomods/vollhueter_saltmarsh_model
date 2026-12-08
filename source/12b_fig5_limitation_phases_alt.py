"""
Figure 5, alternative layout: phases of dominant resource constraint per PFT
in the dynamic community runs.

TO REMOVE after the final decision on the layout of Figure 5
(see 12_fig5_limitation_phases.py for the manuscript version).

Top block: seasonal regime (V1), bottom block: seasonal + tide (V2). Each
panel is one PFT (as in Figure S5) with a horizontal bar per mean salinity
(35, 70, 105 ppt), coloured by the phase of each 10-day bin of the year.

Phases (Supplementary Table S2), evaluated in this order; each bin gets the
first phase whose criterion is met:

1. Low biovolume: mean total biovolume V < 0.01 m³ (hatched)
2. Low stress: resource reduction in the limiting pathway R_dom <= 0.4
3. Light competition: light-limited share of the biovolume L > 0.5
4. Root competition: f_reslim_bg,Forman > 1.2 * f_reslim_bg,ZOI
5. Salt stress: f_reslim_bg,ZOI > 1.2 * f_reslim_bg,Forman
6. Root competition + salt stress: otherwise

R_dom is the reduction in the limiting pathway: 1 - f_reslim_ag if light is
limiting (L > 0.5), otherwise 1 - f_reslim_bg,ZOI * f_reslim_bg,Forman.

All values are first averaged over the ten replicates per 10-day bin of the
year (figure_data/seasonal_dynamics.csv, see 09_prepare_seasonal_data.py);
the phases are classified from these means.

Input:  figure_data/seasonal_dynamics.csv
Output: figures/main/fig5_limitation_phases_alt.png
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

import figure_config as config
from paths import FIGURE_DATA, FIGURES_MAIN

IN_CSV = FIGURE_DATA / "seasonal_dynamics.csv"
OUT_PNG = FIGURES_MAIN / "fig5_limitation_phases_alt.png"

REGIMES = ["V1", "V2"]
DAYS_PER_YEAR = 365
BIN_DAYS = 10
# Labelled ticks every half year, unlabelled ticks at the quarters between.
DAY_TICKS = [0, 180, 360]
DAY_MINOR_TICKS = [90, 270]

# Thresholds (Supplementary Table S2).
LOW_VOLUME = 0.01  # m³; below this, a PFT counts as virtually absent
LOW_STRESS = 0.4   # maximum resource reduction R_dom for low stress
LIGHT_SHARE = 0.5  # light is the limiting resource above this share
DOMINANCE = 1.2    # factor by which one belowground factor must exceed the other

# Phases in the order of Table S2, with their colours (shared with Figure S5).
# Low biovolume is white and hatched.
PHASE_COLORS = {
    "Low biovolume": "white",
    "Low stress": "#cccccc",
    "Light competition": "#d4a017",
    "Root competition": "#225588",
    "Salt stress": "#bb5566",
    "Root competition + salt stress": "#aa88dd",
}
PHASES = list(PHASE_COLORS)
HATCH_COLOR = "0.7"

BAR_HEIGHT = 0.75


# =============================================================================
# Data
# =============================================================================

def read_means():
    """Mean over replicates per scenario, PFT and 10-day bin, with bin limits."""
    df = pd.read_csv(IN_CSV)
    df = df[df["regime"].isin(REGIMES)]
    value_cols = ["total_volume", "f_reslim_bg_Forman", "f_reslim_bg_ZOI",
                  "f_reslim_ag", "light_limited_share"]
    means = (df.groupby(["salinity", "regime", "pft", "day_bin"])[value_cols]
             .mean().reset_index())

    # Bin limits; the last bin also contains day 360 and ends with the year.
    means["bin_start"] = means["day_bin"] * BIN_DAYS
    last_bin = means["day_bin"] == means["day_bin"].max()
    means["bin_end"] = np.where(last_bin, DAYS_PER_YEAR, means["bin_start"] + BIN_DAYS)
    return means


def classify_phases(means):
    """Add the phase of each bin (Table S2)."""
    f_salt = means["f_reslim_bg_Forman"]
    f_zoi = means["f_reslim_bg_ZOI"]
    light_limited = means["light_limited_share"] > LIGHT_SHARE

    # Resource reduction in the limiting pathway (light or water).
    reduction_ag = 1 - means["f_reslim_ag"]
    reduction_bg = 1 - f_zoi * f_salt
    reduction_dom = np.where(light_limited, reduction_ag, reduction_bg)

    # np.select takes the first condition that is true, as in Table S2.
    conditions = [
        means["total_volume"] < LOW_VOLUME,
        reduction_dom <= LOW_STRESS,
        light_limited,
        f_salt > DOMINANCE * f_zoi,
        f_zoi > DOMINANCE * f_salt,
    ]
    means["phase"] = np.select(conditions, PHASES[:-1], default=PHASES[-1])
    return means


# =============================================================================
# Figure
# =============================================================================

def plot_bar(ax, y, bins):
    """One horizontal bar at y, made of one segment per 10-day bin."""
    ax.barh(y, bins["bin_end"] - bins["bin_start"], left=bins["bin_start"],
            height=BAR_HEIGHT, linewidth=0,
            color=[PHASE_COLORS[phase] for phase in bins["phase"]])
    # Hatch the bins with low biovolume.
    low = bins[bins["phase"] == "Low biovolume"]
    ax.barh(y, low["bin_end"] - low["bin_start"], left=low["bin_start"],
            height=BAR_HEIGHT, facecolor="none", edgecolor=HATCH_COLOR,
            hatch="////", linewidth=0)


def plot_panel(ax, data):
    """One bar per salinity for one PFT."""
    for i, salinity in enumerate(config.SAL_DYN):
        plot_bar(ax, i, data[data["salinity"] == salinity])

    ax.set_yticks(range(len(config.SAL_DYN)),
                  [f"{salinity} ppt" for salinity in config.SAL_DYN])
    # Reversed y range: 35 ppt at the top. (invert_yaxis() would flip the
    # shared axis again for every panel.)
    ax.set_ylim(len(config.SAL_DYN) - 0.5, -0.5)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def main():
    config.apply_style()
    plt.rcParams["hatch.linewidth"] = 0.5
    means = classify_phases(read_means())

    fig = plt.figure(figsize=config.figsize_mm(config.WIDTH_FULL_MM, 80))
    # One subfigure per regime (stacked), each with a panel per PFT. Both
    # blocks have day labels, so that their columns align.
    subfigs = fig.subfigures(nrows=len(REGIMES), ncols=1, hspace=0.02)

    for subfig, regime in zip(subfigs, REGIMES):
        axes = subfig.subplots(nrows=1, ncols=len(config.PFTS), sharey=True)
        subfig.suptitle(config.REGIME_LABELS[regime], fontsize="medium")

        for ax, pft in zip(axes, config.PFTS):
            data = means[(means["regime"] == regime) & (means["pft"] == pft)]
            plot_panel(ax, data)
            ax.set_xlim(0, DAYS_PER_YEAR)
            ax.set_xticks(DAY_TICKS)
            ax.set_xticks(DAY_MINOR_TICKS, minor=True)
            # PFT as a column title above the top block only.
            if regime == REGIMES[0]:
                ax.set_title(f"PFT {pft}")

    subfigs[-1].supxlabel("Day of year", fontsize="medium")

    handles = [Patch(facecolor=color, label=phase) for phase, color in PHASE_COLORS.items()]
    handles[0] = Patch(facecolor="white", edgecolor=HATCH_COLOR, hatch="////",
                       linewidth=0, label="Low biovolume")
    fig.legend(handles=handles, loc="outside lower center", ncols=3)

    config.save_figure(fig, OUT_PNG)
    plt.close(fig)


if __name__ == "__main__":
    main()
