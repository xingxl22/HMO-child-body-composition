# Human milk components and growth and body composition at age five

Analysis code for seven milk components measured at five lactation stages and six child outcomes. The scripts have been reorganized into two folders. `original_submission` reproduces the analyses used at first submission; `revision` contains the common-scale update and the additional analyses. The revised milk results replace the original milk results in the revised manuscript.

No participant data, sample-to-participant mapping or access credentials are included. Raw sequence data were deposited in the Genome Sequence Archive under accession CRA055397: https://ngdc.cncb.ac.cn/gsa. These sequence data do not include the private cohort covariates or the sample mapping needed for the epidemiological models.

## Folder contents

| Folder | Contents |
| --- | --- |
| `original_submission` | Participant and milk summaries, Spearman correlations, characteristics regressions, original milk models, alpha-diversity splines, original milk–alpha models, Bray–Curtis tests and taxon-level analyses |
| `revision` | Per-doubling milk and milk–alpha models; matched-sample, feeding, repeated-sampling, secretor and LOQ analyses; sampling overlap; classification checks; baseline comparison; independent covariance checks |

`original_submission/analysis.py` and `mim_core.py` contain the shared calculations. The revision entry point imports these functions so that the model estimators remain the same. `ANALYSIS_MAP.csv` links scripts to manuscript results. Presentation-only files and analyses that were not included in the manuscript or supplements are omitted.

## Software

Install Python dependencies with `python -m pip install -r requirements.txt`. The statistical code uses Python 3.12. The original R session used R 4.5.3. R 4.5 or later is required for the microbiota scripts; install their dependencies with `Rscript original_submission/install_R_dependencies.R`.

Six unmodified ANCOMBC 2.14.0 functions are included under `original_submission/vendor`. They use the matrix interface. Attribution and license information are in `vendor/NOTICE.md`.

## Private cohort inputs

Supply `ds_bc_ana_new4.xlsx` and `ds_hmo_sub.xlsx`, each with a `data` worksheet, in an input directory outside this repository. The same child identifiers must be used throughout. The analysis checks the study's 80 children and 204 milk observations, including one observation per child and stage.

The child file contains these columns:

- Identifiers and covariates: `sub_ID`, `age_f` (months), `sex_fol` (0 female, 1 male), `age_mom_b` (years), `bmi_preprg`, `edum` (1–4; 4 postgraduate), `bw_zscore`, `delivery_f` (1 vaginal, 2 cesarean).
- Body composition: `height` (cm), `BFM`, `FFM_ra`, `FFM_la`, `FFM_rl`, `FFM_ll` (kg), `z_wfa`, `z_hfa`, `z_bfa`, `PBF` (percentage points).
- Feeding: `bfeeding` (months), `formula` (0 never, 1 ever), `formulam` (months among users; missing among never users), `foodsupp_g` (0 before six months, 1 at six months, 2 after six months).
- Other characteristics: `Secretor` (0/1), `weight_add` (kg), `parity_f2` (0 primiparous, 1 multiparous), `age_ges` (weeks), `guarder_g` (1 parents, 2 grandparents or others), `outdoor_min_day`.

The milk file contains `sub_ID`, `stage` (`CM`, `TM`, `MM`, `M2`, `M3`) and the positive concentrations `fl2`, `fl3`, `sl3`, `sl6`, `LNT`, `LNnT`, `sa`, in mg/L. These represent 2′-FL, 3-FL, 3′-SL, 6′-SL, LNT, LNnT and free sialic acid.

FMI is BFM divided by height squared in metres. Appendicular FFMI is the sum of fat-free mass in both arms and both legs divided by height squared. Missing limb measurements are not treated as zero. The 14-characteristic regressions use the same 75 complete observations for the univariable and mutually adjusted fits.

## Run the cohort analyses

Run commands from the repository root, replacing paths with local input and output directories.

```bash
python original_submission/characteristics.py --inputs /path/to/inputs --out /path/to/results/characteristics
python original_submission/run_original.py --inputs /path/to/inputs --out /path/to/results/original
python revision/run_revision.py --inputs /path/to/inputs --out /path/to/results/revision
python revision/validate_results.py --inputs /path/to/inputs --out /path/to/results/revision
```

The original entry point fits Model 1, Model 2 and Model 2 with breastfeeding duration on the within-stage SD scale. The revision entry point fits these models and adds matched-sample Model 1, feeding adjustment, restriction to at least two sampled stages, the within-secretor 2′-FL analysis and analyte-specific exclusion below the LOQ. It reports the per-doubling scale and retains the fixed SD scale for comparison. Use the per-doubling coefficients and covariance matrices for the revised Figure 2, Figure 3B and stage-difference tests.

`Milk_stage_results.csv` contains coefficients, standard errors, 95% CIs, P values and component-specific q values. `Milk_MIM_results.csv` contains joint-zero tests, stage-difference tests and secondary equal-weight means. Covariance matrices are saved separately.

## Microbiota inputs and commands

Additional inputs are:

- `featureTable.sample.total.absolute.txt`: tab-separated ASV table, first column ASV identifier, sample columns containing integer counts.
- `feature.tax_assignments.txt`: tab-separated taxonomy, first column ASV identifier and a `taxonomy` column.
- `Sample_ID_mapping.csv`: private `sample_id` and `sub_ID` mapping for the 72 children.
- `PBF_reference_values.csv`: `sub_ID`, `P50_percent`, `P90_percent`, using the published age- and sex-specific Chinese reference values. These must not be replaced by percentiles calculated from this sample.
- For exact reproduction of the original alpha-diversity results, `Community_analysis_objects.rds` containing the saved 100 rarefactions. Sample names must be in its matrix row names or `sample_id` field. If both are absent, supply the corresponding `Metadata_72.csv` with the original sample order.

```bash
python original_submission/prepare_microbiome.py --inputs /path/to/inputs --out /path/to/results/microbiome
Rscript original_submission/alpha_diversity.R /path/to/inputs /path/to/results/microbiome
python original_submission/alpha_rcs.py --microbiome /path/to/results/microbiome --out /path/to/results/alpha_rcs
python original_submission/bray_curtis.py --microbiome /path/to/results/microbiome --out /path/to/results/bray
Rscript original_submission/ancombc2.R /path/to/results/microbiome /path/to/results/ancom
```

If the saved rarefactions are unavailable, a third argument to `alpha_diversity.R` supplies a seed to regenerate them from bacterial ASV counts. Regenerated rarefactions may differ from the original saved values. Exact checks against the original results require the saved rarefactions or their original averaged indices.

To run both versions of the milk–alpha models, place the resulting `Alpha_indices_72.csv` in the cohort input directory and rerun the original and revision entry points. Without that file the milk–alpha models are skipped and this is recorded in the run summary. The three diversity outcomes are standardized using the 72-child sample SD. The code reports CR1 child-clustered standard errors for these models.

The taxon filter retains assigned taxa detected in at least 30% of children with mean relative abundance at least 0.01%, giving 70 genera and 34 families. It is not applied before diversity calculations. ANCOM-BC2 uses non-rarefied counts. Family counts are aggregated from ASVs, with eligible genera as the bias-estimation reference. The grouped comparison includes 15 children with PBF at or above P90 and 37 below P50.

## Inference and multiplicity

Milk–child stage models use OLS with HC3 standard errors and residual t degrees of freedom. Multiple-informant joint covariance is constructed from child-level HC3 influence contributions with correction G/(G−1); joint tests use Wald F approximations with G−1 denominator degrees of freedom. Milk–alpha models retain the CR1 correction G/(G−1) × (N−1)/(N−K). Unobserved milk stages are not imputed. Two missing maternal BMI values are replaced by the cohort median only in the microbiota analyses.

BH families are separate for 42 joint-zero and 42 stage-difference tests within each milk model and scale; 30 stage-specific tests within each component; six joint tests in the secretor analysis; 21 milk–alpha joint tests and 21 differences; 18 spline overall tests and 18 nonlinear tests; six Bray–Curtis overall tests, six nonlinear tests and 35 milk tests; 420 continuous genus tests, 204 continuous family tests, 70 grouped genus tests and 34 grouped family tests. Secondary equal-weight mean tests are corrected separately. ANCOM-BC2 pseudocount sensitivity uses fit-specific q ≤0.10 across all four fits (0, 0.1, 0.5, 1).

Feeding adjustment includes ever formula use, age at formula introduction minus 12 months among users (zero among never users), and separate indicators for complementary feeding before or after six months. Raw introduction ages remain missing among never users. These variables describe feeding history.

All positive concentrations are retained in the main analysis. The LOQ sensitivity removes only the observation below the analyte-specific LOQ, without replacing low concentrations or deleting other records from that child. Assay limits and validation precision are from the method developed and validated in this study's milk samples and reported by Chen et al. (2019), doi:10.16429/j.1009-7848.2019.10.028. Cohort samples were measured in singlet; replicate precision is not estimated from those single measurements.

## Baseline comparison and controls

The aggregate baseline comparison and sequencing control counts are supplied in `revision/documentation`. They are included as supplied. The 233 individual baseline records and detailed laboratory denoising settings are not bundled.

`revision/baseline_comparison.py` implements Kruskal–Wallis and Pearson chi-square tests when the individual baseline file is available. Its CSV input requires `sub_ID`, `retained` (1 for the 80 included, 0 for the 153 excluded), the continuous variables listed in the script, and `maternal_college`, `paternal_college`, `parity_f2`, `delivery_f`, `Secretor`, `sex_fol`. College indicators are 0/1 and may be missing. Do not reconstruct individual records from the aggregate table.

```bash
python revision/baseline_comparison.py --baseline /path/to/baseline_233.csv --out /path/to/results/baseline_comparison.csv
```

## Verification

`revision/VERIFICATION.md` records the checks performed for this package. Original aggregate milk results are included in `original_submission/reference_results` for numerical comparison. They are references, not model inputs. The independent validator uses normal equations and a stacked sandwich calculation to check the QR-based milk estimates and covariance matrices, then verifies the BH calculations.
