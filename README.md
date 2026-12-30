# Repeat stops after a restart: code and results

Code for the paper *Repeat stops after a restart and the counting of failures in automated production lines* by Seunghwan Song.

The analysis measures how often a machine stops again soon after a restart, estimates the run time up to which a stop with the same alarm is more likely a return of the last fault than a new stop (the return window), and compares three ways of counting stops.

## Data

The scripts read `raw_data.csv` of the PIADE data set (Tosato et al., 2022), which contains the event logs of five packaging machines. The file is not included here. Download it from <https://doi.org/10.5281/zenodo.7071747> (CC BY 4.0) and place it in the main folder of this repository. MD5 of the file used: `a0fc01fbfc9414b0f754cd0a8e70c429`.

The paper also uses motor current from a conveyor in battery cell production. These data are confidential. The data, the script and the results of that part (Section 5.7, Figure 6 and Table 4) are not in this repository.

## Contents

| Folder | Content |
|---|---|
| `analysis/packaging_analysis.py` | Main analysis: rate ratios, return windows, alarm groups, return-time models, counting, simulated logs |
| `analysis/additional_checks.py` | Ordinary ratio, shorter strata, fixed windows, results by alarm, simulated bad spells. Written independently of the main script; it also recomputes the main ratios and windows |
| `results/` | Results behind the paper. `numbers_*.json` give value, 95% limits and definition for each number |
| `figures/` | Scripts that write Figures 1 to 5 as editable draw.io files |

| Paper | File in `results/` |
|---|---|
| Table 1 | `numbers_packaging.json`, `checks_ordinary.csv` |
| Table 2 | `checks_alarms.csv` |
| Table 3 | `fig6_accounting.csv` |
| Figure 2 | `fig4_simulation.csv`, `fig4_windows.csv` |
| Figure 3 | `fig3_profile.csv` |
| Figure 4 | `model_gof.csv`, `fig5_windows.csv`, `checks_strata.csv` |
| Figure 5 | `fig6_accounting.csv`, `fig6_holds.csv` |

The numbers in the file names are working numbers and differ from the figure numbers of the paper.

## Use

```
pip install -r requirements.txt

python analysis/packaging_analysis.py --data raw_data.csv --out out --reps 200 --stages describe,windows,account,pairs,extra,sim
python analysis/packaging_analysis.py --data raw_data.csv --out out --reps 50 --model-boot 100 --stages model
python analysis/additional_checks.py --data raw_data.csv --out out

python figures/make_figure_3.py
```

The `model` stage is by far the longest. It keeps finished pieces in `out/cache/` and continues from there when the same command is given again. All random numbers have fixed seeds. The figure scripts read `results/` and write `figures/Figure_n.drawio`, which can be opened and exported with draw.io.

Run with Python 3.13, numpy 2.5, pandas 3.0 and scipy 1.18.

## Licence

Code: MIT, see `LICENSE`. The files in `results/` are derived from PIADE (CC BY 4.0); please cite that data set when using them.
