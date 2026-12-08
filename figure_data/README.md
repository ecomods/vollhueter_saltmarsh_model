# Figure data

Eight tables used by the figure scripts, written by
`source/01_prepare_figure_data.py` and `source/09_prepare_seasonal_data.py`
(`seasonal_dynamics.csv`) from `model_output/`. Salinity is in ppt,
`n` is the replicate and biovolume is in m³.

| File | Figures | Content |
| --- | --- | --- |
| `comm_mat.csv`, `mono_mat.csv` | 2 | mean total biovolume per salinity (rows) and PFT (columns), community and monocultures |
| `grouped_pft_static.csv` | 3 | static community runs, one row per salinity, PFT and replicate: time means of total biovolume, biovolume per plant, height `h_ag` (m), aboveground/belowground biovolume ratio (`ag_bg_ratio`) and number of plants |
| `grouped_all_static.csv` | 2, 3 | the same for the whole community (`pft` = 0) |
| `grouped_pft_mono_static.csv` | 2, S3 | the same for the monocultures |
| `summary_pft_tv.csv` | 4 | static and dynamic community runs: mean, minimum and maximum across replicates of the time-mean total biovolume per salinity, regime (`variant` V0-V2) and PFT |
| `ts_total_volume.csv` | 4 | static and dynamic community runs: mean total biovolume across replicates per PFT and output day (`time_days`); `version` is salinity and regime, e.g. `35_V1` |
| `seasonal_dynamics.csv` | 5, S4, S5 | static and dynamic community runs: biovolume and resource limitation per scenario, PFT, replicate and 10-day bin of the year; see [Seasonal dynamics](#seasonal-dynamics) |

The analysis uses output from years 5-10 and excludes plants younger than
10 days. After filtering, steps without plants count as zero total biovolume
and zero plants; per-plant means exclude these steps.

Per-plant values are blank when no plants aged at least 10 days occur in
that PFT or community during the replicate's analysis period.

## Seasonal dynamics

`seasonal_dynamics.csv` is written by `source/09_prepare_seasonal_data.py`
and used by `source/10_figS4_seasonal_timing.py`,
`source/11_figS5_resource_limitation.py` and
`source/12_fig5_limitation_phases.py` (Figures 5, S4 and S5). It
contains the community runs: V0 (static runs at 35, 70 and 105 ppt), V1 and
V2. There is one row per scenario, PFT, replicate and 10-day bin of the
year. Each value is the mean over the output steps of that bin in years
5-10. Output steps are every 10 days, so they fall on day of year 0, 10, ...
in one year and 5, 15, ... in the next; each bin combines both and contains
all years. The figures use the mean over the replicates.

| Column | Content |
| --- | --- |
| `scenario`, `salinity`, `regime` | e.g. `70_V1`; mean salinity (ppt); `V0` static, `V1` seasonal, `V2` seasonal + tide |
| `pft`, `replicate` | PFT 1-4, replicate 1-10 |
| `day_bin`, `day_of_year` | bin 0-35 (days 0-9, 10-19, ...; day 360 is in bin 35), mean day of year of its output steps |
| `salinity_ppt` | porewater salinity input on these days (ppt) |
| `total_volume` | total biovolume of the PFT (m³) |
| `n_plants` | number of plants of the PFT |
| `f_reslim_bg_Forman` | belowground resource factor caused by salinity (0-1, 1: no effect), Forman response of the PFT to `salinity_ppt` |
| `f_reslim_bg_ZOI` | belowground root competition factor (0-1, 1: no competition): model output `belowground_resources` divided by the Forman factor at the plant's salinity |
| `f_reslim_ag` | light competition factor, model output `aboveground_resources`: share of the crown area where the plant is the tallest (1: not shaded) |
| `belowground_resources` | model output, product of `f_reslim_bg_Forman` and `f_reslim_bg_ZOI` at plant level |
| `light_limited_share` | share of the biovolume in plants with `res_ag < res_bg`, i.e. limited by light rather than belowground resources |
| `relative_growth` | sum of the model output `grow` divided by `total_volume` (per day); negative means the PFT shrinks |
| `deaths` | plants that disappeared since the previous output step (per 10 days) |

`f_reslim_bg_ZOI`, `f_reslim_ag`, `belowground_resources` and
`light_limited_share` are weighted by plant volume, because a plain mean
over plants is dominated by the many small seedlings, which are nearly
always shaded. These columns and `relative_growth` are blank when the PFT
has no plants in that bin.
