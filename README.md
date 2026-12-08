# Numerical Analysis of Ultimate Ruin Probability under a Markov-Modulated Jump-Diffusion Risk Model

This repository provides the R implementation accompanying the Final Year Project on ultimate ruin probabilities in a Markov-modulated jump-diffusion risk model with hyperexponential claim sizes.

## Contents

- `FYP_Ruin_Analysis.R` — complete R source code for the two-stage numerical study.

## What the code does

The script carries out two stages:

1. **Literature-baseline reproduction** — reproduces the two-component hyperexponential baseline using the parameter set attributed in the thesis to Bu et al. (2026), Table 5.1.
2. **Three-component extension** — implements the three-component hyperexponential model. The extension is constructed to preserve the baseline expected claim size; the split weights and adjusted rates are a modelling construction rather than a parameter set reported in the reference paper.

The numerical workflow includes characteristic-root and scale-function calculations, fixed-point iteration, Monte Carlo comparison, numerical-stability checks, and sensitivity analysis. The script also saves numerical tables, figures, run configuration, and R session information.

## Requirements

- R (a recent version is recommended).
- No additional third-party R packages are required; the implementation uses base R and its standard recommended packages.

## How to run

1. Download `FYP_Ruin_Analysis.R` from this repository.
2. Open the file in RStudio, or place it in your R working directory.
3. In RStudio, restart the R session if desired, then run:

   ```r
   source("FYP_Ruin_Analysis.R")
   ```

The script runs the complete two-stage analysis automatically. At the beginning of the file, `FYP_DESKTOP_DIR` is an optional output-directory override. Leave it as an empty string (`""`) to let the script detect the Desktop folder automatically. If no conventional Desktop folder is available, the current R working directory is used. You may set `FYP_DESKTOP_DIR` to an existing directory on your own computer.

## Main numerical settings

The default run uses:

- Reserve grid: `x_max = 40`, `n_grid = 401`.
- Fixed-point tolerance: `tol = 1e-7`.
- Maximum fixed-point iterations: `max_iter = 5000`.
- Initial reserves: `5` and `10`.
- Monte Carlo paths: `5,000` per reserve/state combination.
- Monte Carlo horizons: `200`, `500`, `1000`, and `2000`.
- Random seed: `2026`.

These settings are defined in the final execution block of `FYP_Ruin_Analysis.R` and can be adjusted there when conducting additional experiments. For exact reproduction of the thesis results, retain the default settings.

## Interpreting the Monte Carlo results

Monte Carlo estimates are finite-horizon ruin probabilities, not direct estimates of ultimate ruin probabilities. Paths that have not experienced ruin by the selected simulation horizon are right-censored; they should not be interpreted as paths that can never experience ruin. The script reports confidence intervals and censoring diagnostics to make this distinction explicit.

## Output

The script creates an `FYP_Ruin_Analysis` folder and a ZIP archive in the selected output directory. The folder contains the baseline reproduction, three-component extension, comparison results, numerical tables, figures, convergence and stability diagnostics, and session/configuration records.

## Reproducibility note

The literature-baseline inputs and the construction of the three-component extension are documented in the thesis. The three-component split preserves the expected claim size of the baseline model; it should not be described as a parameter set directly published by the reference paper.
