# GWRFH
R code for the simulation study of the Geographically Weighted Fay–Herriot (GWRFH) model for small area estimation

# Geographically Weighted Fay–Herriot (GWRFH) – Simulation study

R code for the Monte Carlo simulation study in the paper:

> Schirripa Spagnolo, F., Salvati, N., Giusti, C., Moretti, A. *Measuring Educational Poverty in Italy: A Geographically Weighted Fay–Herriot Approach*. Manuscript under revision.

The code implements the **Geographically Weighted Fay–Herriot (GWRFH)** EBLUP, with:
- synthetic prediction for out-of-sample areas;
- bandwidth selection by GWRFH-specific leave-one-area-out cross-validation (fixed or adaptive bandwidth) or by linear GWR cross-validation;
- Gaussian or bisquare kernel.

The simulation compares GWRFH with the Fay–Herriot (FH), spatial FH, nonparametric FH (NPFH) and nonstationary FH (NSFH) estimators. The data are generated within the script, so no input files are needed.

## Files

| File | Content |
|---|---|
| `simulations/FH_GWR_AllBand.R` | GWRFH functions (`eblup_fh_gwr()`, `select_band()`, `gwrfh_cv_score()`, `fit_gwrfh_core()`, `predict_gwrfh_out()`) |
| `simulations/Simulations_FHGWR.R` | Monte Carlo study: 500 replications, 100 areas, 20% out-of-sample |

## Usage

```r
library(spgwr)
source("simulations/FH_GWR_AllBand.R")

fit <- eblup_fh_gwr(
  y = direct, X = X, vardir = vardir,
  lon = lon, lat = lat, m = m, area = area,
  X.out = X.r, lon.out = lon.r, lat.out = lat.r, m.out = m.r, area.out = area.r,
  band_method = "cv_gwrfh_adapt",   # "cv_gwrfh", "cv_gwrfh_adapt", "cv_linear", "cv_linear_adapt"
  kernel = "gauss"                  # "gauss" or "bisquare"
)
fit$Est   # EBLUP by area
```

To reproduce the simulation, set the working directory to `simulations/` and run `Simulations_FHGWR.R`. The script runs in parallel; set `numCores` to fit your machine.

## Requirements

R packages: `MASS`, `nlme`, `spgwr`, `sae`, `NSAE`, `emdi`, `doParallel`, `SemiPar`, `cluster`.

## Citation

If you use this code, please cite the paper above (full reference to be added on publication).

## License

This code is released under the [MIT License](LICENSE).
