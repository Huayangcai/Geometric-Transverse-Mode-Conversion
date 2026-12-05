# Geometric Transverse Mode Conversion in Convergent Estuaries

This repository provides the MATLAB code used to reproduce the numerical figures for a theoretical study of geometry-induced transverse tidal-mode conversion in convergent estuaries.

The script combines a transverse-mode (Galerkin) model, first-order perturbation theory, longitudinal finite elements, and an independent two-dimensional Q1 finite-element calculation. It also examines resonance splitting, modal mixing, numerical convergence, and energy balance.

## Requirements

* MATLAB R2020a or later
* No additional MATLAB toolboxes

## Run

Download `generate_grl_figures_tiled_fixed.m`, open MATLAB in the folder containing the file, and run:

```matlab
generate_grl_figures_tiled_fixed
```

The script automatically creates a `figures/` subfolder containing:

* `Fig1`–`Fig4`: four main-text figures
* `FigS1`–`FigS6`: six supporting-information figures
* Each figure in `.pdf`, `.png`, and editable MATLAB `.fig` formats
* `results.mat`: numerical results and parameters used to generate the figures

## Default parameters

The forced-response examples use dimensionless parameters `W0 = 1.4`, `mu = 0.5`, `Om = 2`, `R = 0.1`, `yu = 0.08`, and maximum transverse mode `N = 8`. The weak-convergence avoided-crossing example uses `muRes = 0.05`; convergence tests sweep additional values of `mu`.

**Note:** The results are synthetic, not observational data. At `mu = 0.5`, the first-order perturbation solution is not expected to be quantitatively accurate; the script reports its actual errors. The coupled-mode reference is a finite-mode numerical approximation, not an exact full two-dimensional solution.
