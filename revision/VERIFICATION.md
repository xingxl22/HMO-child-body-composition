# Verification

Checks performed on 2 December 2026 using the available cohort input files:

- Reran the original Model 1, Model 2 and breastfeeding-duration models. All 630 stage results and 126 original joint models matched the saved aggregate references within 1e-7.
- Reran the common-scale models and all milk sensitivity analyses: 1,500 stage rows and 300 joint models. Per-doubling estimates, confidence limits, standard errors, P values, q values and sample sizes matched the corresponding supplied Supplementary Data S1 worksheets exactly at stored CSV precision.
- Independently checked the 1,500 stage rows and 300 joint covariance calculations using normal equations and a stacked sandwich calculation. Maximum absolute differences were approximately 1.1e-13 for stage coefficients, 4.3e-14 for stage standard errors, 7.6e-13 for covariance entries and 8.5e-15 for joint P values. All 50 component-model BH30 families and all joint BH families passed.
- Reran the 168 univariable and mutually adjusted characteristics estimates. Coefficients, standard errors, confidence limits, P values and sample sizes matched the supplied workbook within 1e-7.
- Checked Python syntax and the correspondence between included scripts and reported analysis families. The six vendored ANCOMBC source files were retained unchanged.

R is not installed in the verification environment. The microbiota R scripts, microbiota models requiring private intermediate objects, and the 233-record baseline comparison were not rerun for this package. Their required inputs and commands are listed in the main README. Earlier validation results are not presented as new execution checks.

Numerical check reports are in `verification`. Participant identifiers and participant-level output files are excluded from the package.
