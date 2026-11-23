"""
Seasonal timing of PFT biovolume and porewater salinity (revision).

Total biovolume of each PFT in the community runs is averaged by day of
year over years 5-10, and plotted together with one year of the salinity
input. Output steps are every 10 days; since a year has 365 days, they fall
on day of year 0, 10, ... in one year and 5, 15, ... in the next. Pairs of
neighbouring days (0 and 5, 10 and 15, ...) are therefore combined into
10-day bins, so that every bin contains all years. Steps without plants
count as 0 biovolume, as in Figure 4.

Figures:
- per regime (V0, V1, V2): rows are mean salinities, columns PFTs;
  biovolume on the left axis (thick: mean, thin: the 10 replicates, each
  averaged over the years) and salinity on the right axis;
- normalised (V0, V1, V2): all PFTs in one panel, each mean divided by its own
  maximum.
Thin vertical lines mark the bin of maximum mean biovolume (not for V0).

Prints the day of year of each biovolume maximum.

Input:  model_output/community/, model_input/salinity/
Output: figures/review/seasonal_timing_{V0,V1,V2}.png,
        figures/review/seasonal_timing_normalised.png
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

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
MEAN_LINEWIDTH = 1.2
REPLICATE_LINEWIDTH = 0.4
REPLICATE_ALPHA = 0.35
PEAK_LINEWIDTH = 0.6


def load_community():
    """Cleaned plant rows of V0 (static runs at 35, 70, 105 ppt), V1 and V2."""
    static = utils.load_static_community()
    v0 = static[static["salinity"].isin(config.SAL_DYN)].copy()
    v0["variant"] = "V0"
    v0["version"] = v0["salinity"].astype(str) + "_V0"
    return pd.concat([v0, utils.load_dynamic_community()], ignore_index=True)


def biovolume_by_day_of_year(df):
    """
    Total biovolume per PFT and 10-day bin of the year.

    Returns the replicate curves (mean over the years of each replicate) and
    the mean curves (mean over replicates). day_of_year is the mean day of
    the output steps in a bin.
    """
    versions = [f"{sal}_{var}" for sal in config.SAL_DYN for var in config.VARIANT_LEVELS]
    per_step = utils.fill_missing_steps(
        df.groupby(["version", "pft", "n", "time"]).agg(total_volume=("volume", "sum")),
        {"version": versions, "pft": config.PFTS},
    ).reset_index()
    day = (per_step["time"] / SECONDS_PER_DAY).round().astype(int)
    per_step["day_of_year"] = day % DAYS_PER_YEAR
    per_step["day_bin"] = np.minimum(per_step["day_of_year"] // BIN_DAYS, LAST_BIN)

    replicates = (
        per_step.groupby(["version", "pft", "n", "day_bin"])
        .agg(total_volume=("total_volume", "mean"), day_of_year=("day_of_year", "mean"))
        .reset_index()
    )
    means = (
        replicates.groupby(["version", "pft", "day_bin"])
        .agg(total_volume=("total_volume", "mean"), day_of_year=("day_of_year", "mean"))
        .reset_index()
    )
    return replicates, means


def select(df, version, pft):
    return df[(df["version"] == version) & (df["pft"] == pft)]


def peak_day(curve):
    """Day of year of the bin with the maximum mean biovolume."""
    return curve.loc[curve["total_volume"].idxmax(), "day_of_year"]


def read_salinity_year(salinity, variant):
    """First year of one salinity input file as day of year and salinity (ppt)."""
    df = pd.read_csv(SALINITY_DIR / f"{salinity}_{variant}.csv").iloc[:DAYS_PER_YEAR]
    # Columns: t_step (s) and two identical salinity columns (kg/kg).
    return df["t_step"] / SECONDS_PER_DAY, df.iloc[:, 1] * 1000.0


def draw_salinity(ax, salinity, variant):
    """Salinity on a right-hand twin axis below the biovolume; returns the twin axis."""
    ax_sal = ax.twinx()
    if variant == "V0":
        ax_sal.axhline(salinity, color=SALINITY_COLOR, linewidth=0.7)
    else:
        day, salinity_ppt = read_salinity_year(salinity, variant)
        ax_sal.plot(day, salinity_ppt, color=SALINITY_COLOR, linewidth=0.7)
    ax_sal.set_ylim(0, 210)
    ax_sal.spines["right"].set_visible(True)
    ax.set_zorder(ax_sal.get_zorder() + 1)
    ax.patch.set_visible(False)
    return ax_sal


def format_day_axis(ax):
    ax.set_xlim(0, DAYS_PER_YEAR)
    ax.set_xticks(np.arange(0, 361, 90))


def plot_per_regime(replicates, means, variant):
    """Rows: mean salinity; columns: PFT. Biovolume (left) and salinity (right)."""
    fig, axes = plt.subplots(
        nrows=len(config.SAL_DYN), ncols=len(config.PFTS),
        figsize=config.figsize_mm(config.WIDTH_FULL_MM, 120),
        sharex=True,
    )
    for row, salinity in enumerate(config.SAL_DYN):
        version = f"{salinity}_{variant}"
        for col, pft in enumerate(config.PFTS):
            ax = axes[row, col]
            color = config.pft_color_map[pft]
            ax_sal = draw_salinity(ax, salinity, variant)

            for _, rep in select(replicates, version, pft).groupby("n"):
                ax.plot(rep["day_of_year"], rep["total_volume"], color=color,
                        linewidth=REPLICATE_LINEWIDTH, alpha=REPLICATE_ALPHA)
            mean = select(means, version, pft)
            ax.plot(mean["day_of_year"], mean["total_volume"], color=color,
                    linewidth=MEAN_LINEWIDTH)
            if variant != "V0":
                ax.axvline(peak_day(mean), color=color, linewidth=PEAK_LINEWIDTH)
            ax.set_ylim(bottom=0)
            format_day_axis(ax)

            if row == 0:
                ax.set_title(f"PFT {pft}")
            if col < len(config.PFTS) - 1:
                ax_sal.set_yticklabels([])
            else:
                ax_sal.set_ylabel(f"{salinity} ppt", rotation=270, va="bottom")

    fig.supxlabel("Day of year", fontsize="medium")
    fig.supylabel("Total biovolume (m³)", fontsize="medium")
    fig.suptitle(f"{config.REGIME_LABELS[variant]}: biovolume (colour, left) and "
                 "porewater salinity (grey, right, ppt)",
                 fontsize="medium")
    config.save_figure(fig, OUT_DIR / f"seasonal_timing_{variant}.png")
    plt.close(fig)


def plot_normalised(means):
    """Rows: mean salinity; columns: V0, V1, V2. All PFTs scaled to their maximum."""
    fig, axes = plt.subplots(
        nrows=len(config.SAL_DYN), ncols=len(config.VARIANT_LEVELS),
        figsize=config.figsize_mm(config.WIDTH_FULL_MM, 120),
        sharex=True, sharey=True,
    )
    for row, salinity in enumerate(config.SAL_DYN):
        for col, variant in enumerate(config.VARIANT_LEVELS):
            ax = axes[row, col]
            version = f"{salinity}_{variant}"
            ax_sal = draw_salinity(ax, salinity, variant)
            for pft in config.PFTS:
                color = config.pft_color_map[pft]
                mean = select(means, version, pft)
                ax.plot(mean["day_of_year"], mean["total_volume"] / mean["total_volume"].max(),
                        color=color, linewidth=MEAN_LINEWIDTH)
                if variant != "V0":
                    ax.axvline(peak_day(mean), color=color, linewidth=PEAK_LINEWIDTH)
            ax.set_ylim(0, 1.05)
            format_day_axis(ax)

            if row == 0:
                ax.set_title(config.REGIME_LABELS[variant])
            if row == len(config.SAL_DYN) - 1:
                ax.set_xlabel("Day of year")
            if col < len(config.VARIANT_LEVELS) - 1:
                ax_sal.set_yticklabels([])
            else:
                ax_sal.set_ylabel(f"{salinity} ppt", rotation=270, va="bottom")

    fig.supylabel("Biovolume relative to its maximum", fontsize="medium")
    handles = [
        Line2D([], [], color=config.pft_color_map[pft], linewidth=MEAN_LINEWIDTH,
               label=f"PFT {pft}")
        for pft in config.PFTS
    ] + [Line2D([], [], color=SALINITY_COLOR, linewidth=0.7, label="Salinity (ppt, right)")]
    fig.legend(handles=handles, loc="outside lower center", ncols=len(handles))
    config.save_figure(fig, OUT_DIR / "seasonal_timing_normalised.png")
    plt.close(fig)


def main():
    config.apply_style()
    replicates, means = biovolume_by_day_of_year(load_community())

    for variant in config.VARIANT_LEVELS:
        plot_per_regime(replicates, means, variant)
    plot_normalised(means)

    dynamic = means[~means["version"].str.endswith("V0")]
    peaks = dynamic.loc[dynamic.groupby(["version", "pft"])["total_volume"].idxmax()]
    print("Day of year of the maximum mean biovolume (rows: scenario, columns: PFT):")
    print(peaks.pivot(index="version", columns="pft", values="day_of_year").round().to_string())


if __name__ == "__main__":
    main()
