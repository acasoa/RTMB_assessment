# Integrated Stock Assessment of Snappers using RTMB

## Overview

This repository contains a bespoke, fully integrated stock assessment model developed in **RTMB** (R for TMB) for four Snapper stocks (*Lutjanus analis*, *Lutjanus jocu*, *Lutjanus synagris*, *Ocyurus chrysurus*). The model integrates three sources of data: historical catch, a fishery-dependent CPUE index, and length compositions, as well as life-history data from literature.

It was developed as a validation and modernization exercise, reimplementing a previously published SS3 assessment (Soares et al., 2025) into a highly flexible, open-source R framework.

**Reference Publication:** [Soares et al. (2025) - DOI: 10.1111/fme.70008](https://doi.org/10.1111/fme.70008)

## Model Structure

The model follows an age-structured, statistical catch-at-age approach adapted for data-limited and data-moderate scenarios: 
- **Population Dynamics:** Exponential decay with Baranov catch equations.
- **Recruitment:** Three configurable scenarios: Flat (constant), Beverton-Holt, and Ricker. Recruitment deviations are estimated as random effects with a fixed log-normal standard deviation. 
- **Fishing Mortality:** Estimated annually (72 parameters). 
- **Selectivity:** Length-based logistic curve, estimating `SL50` and `SL95`. 
- **Likelihoods:** - Log-normal for catch and CPUE index. - Multinomial for length compositions.

## Key Results & Validation

| Species | SL50 (cm) | Bratio 2021 | Fmsy | SSBmsy (t) | F/Fmsy 2021 | Status |
|-----------|-----------|-----------|-----------|-----------|-----------|-----------|
| *L. analis* | 39.57 | 0.09 | 0.151 | 2717.99 | 3.89 | Overfished |
| *L. jocu* | 60.82 | 0.36 | 0.83 | 1426.56 | 0.83 | Not overfished |
| *L. synagris* | 21.21 | 0.24 | 0.169 | 2492.72 | 2.40 | Overfished |
| *O. chrysurus* | 31.09 | 0.60 | 0.71 | 5643.38 | 0.24 | Not overfished |

| *L. analis* | *L. jocu* |
|------------------------------------|------------------------------------|
| ![](outputs/Lutjanus_analis_ME_NE/results_2x2.png) | ![](outputs/Lutjanus_jocu_ME_NE/results_2x2.png) |

| *L. synagris* | *O. chrysurus* |
|------------------------------------|------------------------------------|
| ![](outputs/Lutjanus_synagris_ME_NE/results_2x2.png) | ![](outputs/Ocyurus_chrysurus_ME_NE/results_2x2.png) |

**SS3 Baseline & Reproducibility:** The original SS3 input files (`starter.ss`, `controlfile.ctl`, `datafile.dat`, `forecast.ss`) used for comparison are available in the `ss3_baseline/` folder.

## How to Run

1.  Clone this repository.
2.  Ensure you have istalled the following packages: `RTMB`, `RTMBdist`, `SPoRC`, `dplyr`, `scales`, `reshape2`, `future`, `future.apply`, `progressr`.
3.  For each species, place in `data/`: `<sp>.sc1.csv`, `<sp>.index.csv`, `<sp>.LenComp.csv`, `<sp>_LH.csv`.
4.  Set `sp` at the top of the script (e.g. `"Ocyurus_chrysurus"`) and run it. Outputs go to `outputs/<sp>/`..

## Citation

If you use this code or framework in your research, please cite the original assessment: \> Soares, A. et al. (2025). *20 Years Later: Updated Stock Assessment of Snappers in Northeast Brazil Using an Integrated Stock Assessment Framework.* Fisheries Management and Ecology. https://doi.org/10.1111/fme.70008

## Author

**Andrey Soares** *Ph.D. in Fisheries Science \| Stock Assessment & Data-Limited Methods*