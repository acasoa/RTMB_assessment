# Integrated Stock Assessment using RTMB

## Overview

The **Stock Assessment Framework in RTMB** is an open-source framework for implementing age-structured, statistical catch-at-age stock assessments in R using [RTMB](https://github.com/kaskr/RTMB).

The framework was initially developed through the reimplementation of an integrated assessment of four snapper stocks from Northeast Brazil: *Lutjanus analis*, *Lutjanus jocu*, *Lutjanus synagris*, and *Ocyurus chrysurus*. The original assessment was published by [Soares et al. (2025)](https://doi.org/10.1111/fme.70008)

The framework has since been tested using additional Stock Synthesis 3 (SS3) examples, including the SWO_2025 diagnostic model and the SS3 Simple test model. These external examples provide additional test cases beyond the original Lutjanid application.

The project aims to provide a transparent and flexible R-based structure for fitting age-structured stock assessment models, exploring alternative model configurations, and evaluating model performance.



## Model Structure

The model follows an age-structured, statistical catch-at-age approach adapted for data-limited and data-moderate scenarios: 
- **Population Dynamics:** Exponential decay with Baranov catch equations.
- **Recruitment:** Configurable recruitment scenarios, including constant, Beverton-Holt, and Ricker formulations, with recruitment deviations estimated as random effects.
- **Fishing Mortality:** Estimated annually with a random-walk formulation. 
- **Selectivity:** Flexible length-based selectivity parameterization using a modified double-normal formulation, estimating `SL50` and `SL95`. 
- **Likelihoods:** Components for catch, abundance indices, and length-composition data, including Dirichlet-Multinomial treatment of composition data and effective sample size.
- **Diagnostics:** Uncertainty exploration, including jitter analysis, likelihood profiles, and retrospective analysis.

## Applications and validation

The framework has been evaluated across three application and testing groups.

### 1. Lutjanid stocks — original application

The initial application covered four snapper stocks from Northeast Brazil:

- *Lutjanus analis*
- *Lutjanus jocu*
- *Lutjanus synagris*
- *Ocyurus chrysurus*

The repository includes the original SS3 input files used as the reference for this application.

### 2. SWO_2025 — external test case

The framework was also tested using the SWO_2025 diagnostic model made available by the Pacific Community:

- [SWO_2025 repository](https://github.com/PacificCommunity/ofp-sam-swo-2025-diagnostic/tree/main)

This provides an additional test case based on an externally developed SS3 assessment.

### 3. Simple — external test case

An additional test was conducted using the Simple model from the NOAA Fisheries SS3 test-model repository:

- [SS3 test models repository](https://github.com/nmfs-ost/ss3-test-models/tree/main)

This provides a relatively simple external model configuration for testing the framework.

> **Interpretation:** These examples demonstrate that the framework has been exercised with multiple model inputs. They should not be interpreted as a formal validation of every possible model structure or configuration supported by Stock Synthesis.

## Installation

The framework requires R and the packages used by its scripts. The original implementation uses packages including:

- `RTMB`
- `RTMBdist`
- `SPoRC`
- `dplyr`
- `scales`
- `reshape2`
- `future`
- `future.apply`
- `progressr`

Install the required packages in R before running the framework. Package versions and installation instructions should be recorded for each release to support reproducibility.

## How to run

1. Clone or download this repository.
2. Install the required R packages.
3. Prepare the input data files required for the selected stock and place them in the expected `data/` directory.
4. Set the stock identifier (`sp`) in the main script to the stock being analyzed.
5. Run the framework script.
6. Inspect the generated files in `outputs/`.

## Citation

If you use the original Lutjanid assessment or its results, please cite:

> Soares, A. et al. (2025). *20 Years Later: Updated Stock Assessment of Snappers in Northeast Brazil Using an Integrated Stock Assessment Framework.* **Fisheries Management and Ecology**. <https://doi.org/10.1111/fme.70008>

If you use the software framework itself, please cite the repository and the specific release or version used.

## Author

**Andrey Soares**  
*Ph.D. in Fisheries Science \| Stock Assessment and Data-Limited Methods*
