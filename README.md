## Overview
This repository contains R scripts, example data, and results of exposure-response function and the burden of PM<sub>2.5</sub>-related under-five-mortality (U5M).

## Files
- `aggregated_function_condition.R`
  
  Functions for fitting models to aggregated outcomes.
- `Code_example.R`
  
  Example workflow that demonstrates analysis using the provided data.
- `data_example.RData` 
  
  Example data file.
- `Code_spline.R`
  
  Functions for calculating weights and constructing weighted splines.
- `ERF_sim_1000.RData`
  
  Results of the exposure-response function.
- `Burden_country.RData`
 
  Estimated burden of U5M attributed to PM<sub>2.5</sub> exposure.

## Notes

1. The `data_example.RData` file inclues the following object:
   - `data_daily` - Individual records/daily counts.
   - `data_weekly` - Aggregated weekly counts.
   - `data_weekday` - Counts aggregated by day of the week.
   - `X` - Covariate / exposure data used to generate the three datasets above.
   - `beta` - Parameters used to generate the example data.

    `Code_example.R` demonstrates how to estimate `beta` from different outcome data (`data_daily`, `data_weekly` or `data_weekday`) and covariates `X`, using functions in `aggregated_function_condition.R`.
2. `Code_spline.R` includes functions for the calcualtion of weights and weighted splines. 
   - Weights:
     - Previous studies: `estimate_gamma()` to fit gamma distribution parameters to reported exposure summary statistics. `w_calculate_paper()` to calculate weights for exposure values based on the fitted gamma distribution.
     - Data-driven analysis: `w_calculate_data()` to construct empirical cumulative distribution functions from observed exposure values and calculate weights.
   - Weighted splines: `spline_generate()` - to generate weighted splines using the calculated weights and a predefined spline model `bm`.
3. `ERF_sim_1000.RData`
   - Column 1: PM<sub>2.5</sub> concentration values (μg/m<sup>3</sup>).
   - Column 2: Risk ratio (RR) referring to 0 μg/m<sup>3</sup>.
   - Column 3-1001: 999 simulated RR draws.
4. `Burden_country.RData`
   - `AN` - Attributable numbers.
   - `AF` - Attributable fractions.
  
   Estimates are provided for the global level and for 204 individual countries or regions. 