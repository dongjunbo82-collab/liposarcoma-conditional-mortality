# Analysis map

| Script | Purpose |
|---|---|
| population_primary.R | Cohort, competing-risk conditional estimates, shared bootstrap and support flags |
| verify_primary_estimates.py | Separate point-estimate reconstruction |
| followup_support.py | Events, censoring and follow-up-window support |
| survivorship_cod_map.py | COD label mapping using official dictionary |
| survivorship_extension.R | Cause decomposition, age bands and age standardization |
| treatment_sensitivity.R | Treatment subsets and sensitivity intervals |
| population_standardized.R | Supporting covariate-standardized cumulative incidence |
| age_definition_sensitivity.R | Continuous attained-age competing-hazard models |
| age_model_checks.R | Linear-age and top-coded-age checks; apparent aggregate calibration |
| clinical_context_extension.R | Grade, treatment descriptions and myxoid coding checks |
| cardiovascular_smr.py | Expected person-time, SMRs and age/calendar sensitivity analyses |
| validate_cardiovascular_smr.R | Independent expected-count and Poisson-interval checks |
| cancer_period_sensitivity.R | All joint histology-site diagnosis-period checks with paired resampling |
| joint_group_analyses.R | Joint-group counts, crude site contrast, registry-period and recorded-resection checks, and covariate standardization |
| figure_one.R | Figure 1, conditional mortality by histology and site among five-year survivors |
| focus_figures.R | Figures 2 and S1, attained-age risks and conditional mortality profiles |
| download_reference_inputs.py; validate_wonder_reference.py | Public reference retrieval and validation |

Inputs and outputs remain local. The code does not create or upload manuscripts.
The date/age allocation and general-population comparisons are approximations
specified in code; there is no external clinical validation or causal treatment
comparison. Bootstrap draws are shared within each analysis family. Independent
families use their stated seeds and can yield slightly different interval
endpoints for the same point estimate.

The paired crude site contrast is saved to `joint_groups/paired_crude_site_contrast.csv`. Joint-model risks and differences are in the same directory. Figure files and their local source tables are in `figures/`.
