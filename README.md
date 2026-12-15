# Thermochromic alginate phantoms for ultrasound ablation studies in the lung

Figures and analysis code for

> R. H. Vorder Bruegge, A. S. Weitz, H. Wu, C. Burks, Y. Z. Lee, X. Jiang, and
> G. F. Pinton, "Injectable, Tissue-Mimicking Alginate Phantoms With
> Thermochromic Feedback for Ultrasound Ablation Studies in the Lung,"
> *Ultrasound in Medicine & Biology* (2026).
> https://doi.org/10.1016/j.ultrasmedbio.2026.10.021

## Contents

| Path | Description |
|------|-------------|
| `code/` | MATLAB and Python implementations of the calibration and temperature-mapping analysis. See `code/README.md` for usage. |
| `figures/` | Figures from the article. |

## Calibration dataset

The calibration data (the RGB-versus-temperature table, the calibration
gradient photograph and its region-of-interest mask) are in the companion
repository [`thermochromic_phantom`](https://github.com/gfpinton/thermochromic_phantom).
The analysis code includes a built-in copy of the calibration curve, so the
dataset is only needed to repeat the calibration itself.
