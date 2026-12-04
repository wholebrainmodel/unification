# unification

Code and data for the perturbative LSD analysis (Section 7) of

> Kringelbach, M. L. and Deco, G. *One operator to rule them all: Unifying connectome harmonics, turbulence and complex harmonics in brain dynamics.* Submitted.

The analysis perturbs the AAL90 connectome Laplacian with a diagonal operator built from the 5-HT2A receptor density map, δV = −α diag(Receptor). For each coupling α it computes two predictions. The first is the change in multiscale turbulence obtained by passing the placebo phase field through the perturbed resolvent (L + λ²I)⁻¹. The second is the redistribution of harmonic energy obtained from the first-order Rayleigh–Schrödinger eigenvalue shifts within the first 35 harmonics. Each prediction is correlated with the empirical LSD minus placebo change, and the single coupling α* that maximises the product of the two correlations is reported together with the baseline and perturbed spectral gaps.

## Contents

```
matlab/PertEmo_LSD.m          Main analysis script
matlab/LR_version_symm.m      Reorders AAL rows to [1,3,...,89,90,88,...,2]
data/sc90.mat                 sc90: 90x90 structural connectivity (AAL90)
data/mean5HT2A_bindingaal.mat mean5HT2A_aalsymm: 5-HT2A receptor density (column 1 is used)
data/LSD_aal.mat              tc_aal: 15x6 cell array of 90x217 regional BOLD time series
```

## Requirements

MATLAB with the Signal Processing Toolbox (`butter`, `filtfilt`, `hilbert`) and the Statistics and Machine Learning Toolbox (`nanmean`, `zscore`).

## Running

```matlab
cd matlab
PertEmo_LSD
```

The script finds `data/` relative to its own location. It prints the selected coupling, the two profile correlations and the spectral gaps, and draws a two-panel figure of the z-scored empirical and predicted profiles. The manuscript reports α* = 0.0060, R_turb = 0.987, R_energy = 0.805, a baseline gap of 0.2045 and a perturbed gap of 0.2044 (Table 1).

The optional environment variables `ONEOPERATOR_LSD_DATA` and `ONEOPERATOR_LSD_HELPERS` point the script to another folder holding `LSD_aal.mat` or the helper function.

## Notes on the functional data

`tc_aal` holds 15 rows of six cells, each a 90 × 217 matrix of regions by volumes (TR = 2 s). 

## Data sources

- Functional MRI under LSD and placebo: Carhart-Harris, R. L. et al. (2016) *PNAS* 113, 4853–4858, using the preprocessed AAL90 time series of Deco, G. et al. (2018) *Current Biology* 28, 3065–3074. Shared here with permission.
- Structural connectivity: Cabral, J., Kringelbach, M. L. and Deco, G. (2017) *NeuroImage* 160, 84–96.
- 5-HT2A receptor density: Beliveau, V. et al. (2017) *Journal of Neuroscience* 37, 120–128.

Please cite these sources together with the paper when using the data.

