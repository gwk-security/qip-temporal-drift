# Reproduction package: temporal drift in QKD

Code and data for reproducing the simulations and figures in:

> Rafael Duarte Marcelino, Julio Smanioto Garcia, and Matheus Rufino, “Detectability Limits for Intra-Block Temporal Drift in Entanglement-Based Quantum Key Distribution.” DOI to be added.

E91, BB84, and PDL rank-clock simulations use only the Python standard library. Figure generation requires Python 3.12 and the pinned packages in `requirements.txt`.

## Setup

From this directory:

```sh
uv venv --python 3.12 .venv
uv pip install --python .venv -r requirements.txt
```

Run commands below from this directory using `.venv/bin/python`. Full E91 simulation takes about 1 minute. The BB84 paper run takes about 2.5 minutes with four workers. The PDL rank-clock calculation takes about 4 seconds, and figure generation takes about 4 seconds. Times vary by computer.

## Reproduce tables and figures

| Script → command | Output | Article item |
|---|---|---|
| `simulation/e91_protocol.py` → `.venv/bin/python simulation/e91_protocol.py` | `protocol_results.csv`, `protocol_table.tex`, scaling result files | Table 1 and source data for Figures 3–5 |
| `bb84/bb84_drift.py` → `.venv/bin/python bb84/bb84_drift.py --reps 500 --workers 4` | `bb84_results.csv` | Table 2 and Figure 6 |
| `rank_clock/scripts/rank_clock_check.py` → `.venv/bin/python rank_clock/scripts/rank_clock_check.py` | `rank_clock/results/lip_estimates.csv` | Figure 2 data |
| `make_figures.py --figure 1` → `.venv/bin/python make_figures.py --figure 1` | `figures/Figure1.pdf` and PNG preview | Figure 1 |
| `make_figures.py --figure 2` → `.venv/bin/python make_figures.py --figure 2` | `figures/Figure2.pdf` and PNG preview | Figure 2 |
| `make_figures.py --figure 3` → `.venv/bin/python make_figures.py --figure 3` | `figures/Figure3.pdf` and PNG preview | Figure 3 |
| `make_figures.py --figure 4` → `.venv/bin/python make_figures.py --figure 4` | `figures/Figure4.pdf` and PNG preview | Figure 4 |
| `make_figures.py --figure 5` → `.venv/bin/python make_figures.py --figure 5` | `figures/Figure5.pdf` and PNG preview | Figure 5 |
| `make_figures.py --figure 6` → `.venv/bin/python make_figures.py --figure 6` | `figures/Figure6.pdf` and PNG preview | Figure 6 |
| `make_figures.py` → `.venv/bin/python make_figures.py` | All six PDFs and PNG previews | Figures 1–6 |

The figure mapping follows the manuscript's `\\includegraphics` order: the method illustration → Figure 1; rank-clock → Figure 2; protocol rejection → Figure 3; power collapse → Figure 4; detectable amplitude → Figure 5; BB84 detection → Figure 6. Figure generation reads only files in this repository. The seeded method-illustration record and shuffle maxima are included in `figures/`.

Table 1's sinusoidal entries are 5.9%/9.1% aggregate QBER rejections, 4.8%/7.0% CHSH rejections, and 47.0%/97.3% CUSUM rejections at 2,000/8,000 retained rounds. Table 2's `burst_05` entries at target n=500/2,000 are 4.4%/5.8% aggregate and 84.6%/100% CUSUM rejections. Use `--quick` with either simulation for a faster smoke run; quick runs do not reproduce the reported table values.
