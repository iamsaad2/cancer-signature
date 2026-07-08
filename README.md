# Cancer Signatures

Code to reproduce the epidemiologic-signature analysis of cancer incidence and mortality in the United States. Incidence was abstracted from the SEER Research Data, 8 Registries (November 2025 submission, 1975-2023) and mortality from the U.S. mortality data (Mortality - All COD, Aggregated With State, Total U.S.). Rates were age-adjusted to the 2000 U.S. standard population and forecasted with age-period-cohort models.

Scripts read from `input/` and write to `output/`; run them from the repository root.

## *aapc_past folder*
**Objective:** Calculating Average Annual Percent Change (AAPC) using data directly abstracted from SEER database
- **aapc_past_processing.R:** This file processes the cleaned SEER age-stratified files and gives an output ready to be used by Joinpoint Regression Program.
- **AAPC_calculation_incidence.jpt:** This is a template file used in the AAPC calculation by Joinpoint Regression Program for cancer incidence rate. The observed calendar range should be set to 1975-2023.
- **AAPC_calculation_mortality.jpt:** This is a template file used in the AAPC calculation by Joinpoint Regression Program for cancer mortality rate. The observed calendar range should be set to 1975-2023.

## *apc folder*
**Objective:** Forecasting cancer incidence/mortality rates using Age-Period-Cohort model
- **apc_input_processing.R:** This file processes the cleaned SEER age-stratified files and gives an output ready to be used by the age-period-cohort functions (equivalent to the input of the APC webtool, https://analysistools.cancer.gov/apc/).
- **apc_forecast.R:** This file performs forecasting of cancer incidence/mortality rates using Age-Period-Cohort model. We specifically followed the method detailed in Rosenberg et al. (https://pubmed.ncbi.nlm.nih.gov/26063794/). Future population at risk is projected using Joinpoint regression, and the age-specific rates are pooled into an overall age-adjusted rate.
- **apc_postprocessing.R:** This file processes the output from apc_forecast.R and gives the result with cancer incidence/mortality rates and corresponding confidence intervals.

## *aapc_future folder*
**Objective:** Calculating Average Annual Percent Change (AAPC) using past data directly abstracted from SEER database and future data obtained from age-period-cohort models
- **aapc_calculation.R:** This file calculates AAPC using the output from apc_forecast.R. We utilize the *segmented* package to calculate AAPC as the Joinpoint Regression Program is not executable on the Linux platform (unable to perform parallel computing).

## *functions folder*
**Objective:** Various functions required for codes above to run.
