# Blind error estimation for CUR approximation: code and data

Code and data for

> L. Lazzarino, K. J. Pearce, N. Pritchard. *Blind error estimation for CUR approximation.* arXiv:2609.23810, 2026. <https://arxiv.org/abs/2609.23810>

The paper's estimator approximates the Frobenius error of a CUR approximation by sampling the residual on `q` extra columns that were not used to build the CUR. The paper also gives bootstrap and Gaussian (Horvitz–Thompson) confidence intervals for it.

## Contents

```
src/             core routines
  tmi-cur-r.jl     the blind estimator ||(A - A_CUR) S_q||_F  (function tmicur_r)
  gamma_boot.jl    Gaussian (Horvitz-Thompson + delta method) interval  (function horowitz)
  loo-gn.jl        leave-right-out (LRO) estimator of [18], used in Fig. 1
  qr-row-update.jl QR row-insertion update, used in Fig. 3
experiments/     one script per figure/table (parameters for each panel are in the script header)
spectro-matlab/  MATLAB scripts for the spectro-microscopy experiments (need CURISS, see below)
data/spectro-DS1 inputs for Fig. 6b, written by spectro-matlab/blindCUR_for_bs.m
results/         the exact CSV files plotted in the paper
```

| Paper | Script | Data in `results/` |
|---|---|---|
| Fig. 1a, 1b (LRO bias) | `experiments/fig1-lro.jl` | `lro-work/`, `lro-fail/` |
| Fig. 3a, 3b (number of extra columns) | `experiments/fig3-extra-columns.jl` | `extra-col-rel-var/`, `extra-col-rel-var-increase-rank/` |
| Fig. 4a, 4b (accuracy: exponential decay, Frankenstein) | `experiments/fig4-accuracy.jl` | `quality-exp6/`, `qualityp15-frankenstein/` |
| Fig. 5a, 5b (spectro-microscopy DS1, DS2) | `spectro-matlab/blindCUR_experiment.m` | `quality-DS1/`, `quality-DS2/` |
| Fig. 6a (intervals, Chan matrix) | `experiments/fig6a-tables-chan-intervals.jl` | `intervals/` (`bci.csv`, `bci_gau.csv`, `tmi_*.csv`, `err_cur.csv`) |
| Fig. 6b (intervals, spectro-microscopy) | `spectro-matlab/blindCUR_for_bs.m` → `experiments/fig6b-spectro-intervals.jl` | `intervals/bci_spectro.csv` |
| Tables 1–2 (coverage) | `experiments/fig6a-tables-chan-intervals.jl` (coverage printed to screen) | values are in the paper |

Helpers: `experiments/summarize-results.jl <folder>` averages a `results.csv` over trials into the `summary.csv` that is plotted. `experiments/reshape-bs-data.jl <folder>` turns the bootstrap output into the `tmi_all.csv`, `tmi_first.csv` and `err_cur.csv` files.

## Running the Julia experiments

Julia 1.11 or later is required. From the repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. experiments/fig4-accuracy.jl
```

Each script has a parameter block at the top. Set it as described in the script header to get each panel. Outputs go to `output/`, which is not tracked by git, so the paper's CSVs in `results/` are never overwritten. The 10000 × 10000 experiments compute full SVDs and need several GB of RAM and can take hours.

Most scripts do not fix a random seed, so reruns match the paper statistically but not to the last digit.

## Spectro-microscopy experiments (Figs. 5 and 6b)

The data are the DS1 and DS2 datasets of

> M. Meier, L. Lazzarino, B. Shustin, H. Al Daas, P. Quinn. Data supporting the research article entitled: Reducing acquisition time and radiation damage: data-driven subsampling for spectro-microscopy. Zenodo, 2026. <https://doi.org/10.5281/zenodo.18470992>

The CUR index selection (CURISS) and the data loading routines (`hdf2data`, etc.) come from the accompanying code repository: <https://github.com/ralna/Subsampling_imaging_spectro-microscopy>. To rerun:

1. Clone that repository and download the datasets as described there.
2. Copy the two scripts in `spectro-matlab/` into its `sampling/` folder, or add it to the MATLAB path.
3. Run them in MATLAB.
   - `blindCUR_experiment.m` writes `quality-DS*/` (Fig. 5).
   - `blindCUR_for_bs.m` writes `data/spectro-DS1/`, which `experiments/fig6b-spectro-intervals.jl` reads.

No MATLAB is needed to redo the Fig. 6b intervals: `data/spectro-DS1/` is included.

## Notes

- The Frankenstein matrix is called `"frankestain"` in the code. The paper lists its fourth block as `lotkin`, but the code that produced the figures uses `hilb` (`matrixdepot("hilb", 2500)`).
- The bootstrap scripts write `bci*.csv` on the *squared* error scale. The paper plots their square roots (Algorithm 1, line 7). The Gaussian interval (`bci_gaussian*.csv`) is already on the Frobenius scale. Rerunning `fig6b-spectro-intervals.jl` reproduces the Gaussian bounds in `results/intervals/bci_spectro.csv` (`lower_n`, `upper_n`) exactly.
- In the code, the function `horowitz` computes the Gaussian interval of Section 5.1 (Horvitz–Thompson variance with the delta method).

## License

MIT, see `LICENSE`. The spectro-microscopy code and data referenced above have their own licenses.
