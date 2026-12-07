<p align="center">
  <a href="https://gwksecurity.com">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset=".github/gwk-logo-light.png">
      <img alt="GWK Security" src=".github/gwk-logo-dark.png" width="320">
    </picture>
  </a>
</p>

<h1 align="center">Temporal drift in QKD: when the order of errors matters</h1>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24951665"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24951665.svg" alt="DOI"></a>
  <img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="MIT license">
  <img src="https://img.shields.io/badge/python-3.12-blue.svg" alt="Python 3.12">
</p>

Quantum key distribution (QKD) checks the health of a link by averaging the errors in each block. An average hides *when* the errors happened. If the polarization alignment of a fiber link wanders inside a block, the average error rate and the CHSH value can stay the same while the link degrades.

This repository accompanies the article **"Detectability Limits for Intra-Block Temporal Drift in Entanglement-Based Quantum Key Distribution"** by Rafael Duarte Marcelino, Julio Smanioto Garcia and Matheus Rufino. The article shows how small such a drift can be and still be detected from outcomes that the protocol already discloses, and it gives a test that reaches that limit.

<p align="center">
  <img src=".github/overview.png" alt="Share of blocks flagged as drifting by the average error rate, the CHSH value and the CUSUM test on the order of errors, in a simulated E91-type link with sinusoidal polarization drift" width="760">
</p>

## Key results

- **The limit.** In a disclosed sample of *n* outcomes, the smallest detectable drift amplitude scales as *n*<sup>−1/2</sup>. A cumulative-sum (CUSUM) test on the order of the errors reaches this rate.
- **What the averages miss.** In a simulated E91-type link with sinusoidal polarization drift, the CUSUM test flags 47.0% and 97.3% of blocks (2,000 and 8,000 rounds). The aggregate error rate flags 5.9% and 9.1%, and CHSH 4.8% and 7.0%.
- **Beyond E91.** In a BB84 example with a time-localized intercept-resend, the CUSUM test flags 84.6% and 100% of blocks, against 4.4% and 5.8% for the aggregate test.
- **No extra cost.** The test only reorders data that parameter estimation already discloses. It complements error correction and privacy amplification; it does not replace them.

Every number above can be regenerated from this repository in a few minutes. The overview image is drawn from `simulation/protocol_results.csv` by `.github/make_readme_figure.py`.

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

## How to cite

If you use this code, please cite the software record and the article:

> R. D. Marcelino, J. S. Garcia and M. Rufino. *Detectability Limits for Intra-Block Temporal Drift in Entanglement-Based Quantum Key Distribution* — reproduction package, v1.0.0. Zenodo, 2026. https://doi.org/10.5281/zenodo.24951665

The article reference will be added here after publication. Citation metadata is also in [`CITATION.cff`](CITATION.cff).

## About GWK Security

<a href="https://gwksecurity.com"><picture>
  <source media="(prefers-color-scheme: dark)" srcset=".github/gwk-logo-light.png">
  <img src=".github/gwk-logo-dark.png" alt="GWK Security" width="160" align="right">
</picture></a>

[GWK Security](https://gwksecurity.com) develops quantitative intelligence for cryptographic and quantum exposure. Its Quantum Exposure Index (IEQ) measures exposure to quantum-breakable cryptography in a comparable, explainable score, with a public methodology. This work is part of its research on the physical layer of quantum-safe communication.

Contact: [contato@gwksecurity.com](mailto:contato@gwksecurity.com)

## License

Code and data are released under the [MIT License](LICENSE).
