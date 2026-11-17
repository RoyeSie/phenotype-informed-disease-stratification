# Workflow and implementation notes

## 1. Stages and defaults

The authoritative defaults are in `00_config.R`.

| Stage | Implementation | Defaults / purpose |
| --- | --- | --- |
| Bootstrap indices | `01_bootstrap_indices.R` | 250 resamples; cases and controls sampled separately with replacement; seed `1000 + repeat` |
| Feature selection | `02_feature_selection.R`, `methods/feature_selection/` | LASSO, elastic net, and XGBoost candidates |
| Penalized regression | `lasso.R`, `elnet.R` | Binomial models; 5-fold CV; `lambda.min`; alpha 1 / 0.5 |
| XGBoost | `xgboost.R` | Binary logistic objective; 50 rounds; mean-gain and bootstrap-frequency outputs |
| Feature grouping | `03_feature_clustering.R` | Case rows; SVD feature coordinates; K-means, Ward hierarchical clustering, and GMM; feature K 5-10 |
| Feature consistency | `03_feature_clustering.R` | Case portions of the existing bootstrap indices; 250 resamples |
| Representative selection | `03_feature_clustering.R` | One feature per feature cluster; default composite importance / (1 + CV) |
| Patient clustering | `04_patient_clustering.R` | Cases only; featurewise min-max normalization; patient K 3-10; three candidate methods |

In feature-selection and feature-grouping preparation, min-max values are
calculated on the corresponding full input feature set before selecting case
rows for grouping. Patient-clustering features are normalized again among cases.
Constant features are mapped to 0.5 by the normalization helper.

## 2. What the bootstrap measures

The original stratified resamples support feature-selection summaries.
Their case portions are reused to assess feature co-grouping in SVD space.
For a feature pair, consistency is `1 - 4 * var(I)`, where `I` indicates whether
the pair is grouped together in a resample; the R sample variance is used.

The objects being grouped at this stage are **features**, not patients.
Patient clustering is subsequently fitted on the case feature matrix. Neither
this bootstrap nor the patient K comparison is a patient-assignment bootstrap
or an external validation of cluster membership.

## 3. Candidate selection

Feature combinations have conservative, balanced, and exploratory rankings.
The standard final-feature call uses the first balanced ranking and its
recommended feature K. Within a combination, the recommended K is the largest
tested K with consistency at least 0.90, or the K with highest consistency if
none reaches that threshold. Feature K and patient K are separate quantities.

Patient solutions are evaluated with silhouette, Calinski-Harabasz (CH), and
Davies-Bouldin (DB) metrics. Higher silhouette/CH and lower DB are preferred.
The portable implementation retains candidates from two combined scoring rules:

- Scheme A: sum of min-max normalized silhouette, CH, and inverted DB.
- Scheme B: negative sum of the metric ranks (descending silhouette/CH,
  ascending DB).

It also prints a silhouette-only recommendation. This diagnostic is not the
same object as the combined-score outputs. When the combined rules disagree,
the generated files can represent different solutions. Record the selected
method and K before using any candidate in downstream analysis. The generic
defaults alone do not encode every disease-specific choice in the manuscript.

## 4. Inherited behavior requiring care

The analysis R files were imported unchanged; this repository preparation did
not alter algorithms, thresholds, seeds, or historical results.

- Some feature-consistency fitting errors are caught and replaced with random
  feature-group labels. The patient GMM helper also uses random labels if the
  fitted classification is absent. Those fallback paths are visible in
  `03_feature_clustering.R` and `04_patient_clustering.R`; a successful stage exit
  does not establish that all candidate fits succeeded. Do not interpret a
  fallback assignment as a fitted clustering solution. A fail-fast/logged-error
  revision should be considered separately before relying on new production runs.
- Bootstrap row indices have explicit seeds. Parallel penalized-regression CV
  and some feature-clustering fits do not configure a reproducible parallel
  random-number stream. Identical bootstrap indices therefore do not guarantee
  bitwise identical fitted results across fresh runs, package versions, and
  worker counts. Preserve the actual fitted outputs and software environment.
- Input uniqueness, coding, finite numeric values, and sufficient selected
  features for the candidate K values must be checked before analysis.
- Some clustering/distance calculations scale quadratically with case count.
  `n_cores` is a worker/thread setting, not a memory cap or a guarantee of full
  CPU utilization. Large analyses require separate resource planning.
- Package presence is checked, but dependencies are not version-locked. The
  lightweight repository tests do not run `glmnet`, XGBoost, or the full pipeline.

These are implementation observations, not evidence that a historical study
run encountered those failure paths. Historical results require their own run
records; none are included in this repository.

## 5. Downstream boundary

The output keep/phenotype files contain subgroup cases plus the original
controls. Other subgroup cases must not be relabeled as controls.
These files are preparation outputs, not completed GWAS or leakage-safe PRS
training/evaluation. Any later discovery/validation/test splitting must keep
all-case and subgroup identities consistent and freeze tuning before final test
evaluation. No PRS split or stacking implementation is supplied in this import.

## 6. Data and provenance

The original portable input CSV was deliberately omitted because its synthetic
provenance was not established during preparation. `examples/` instead provides
a deterministic artificial-data generator. No participant data, individual
predictions, genotype files, or fitted study outputs were imported.

The original English and Chinese user guides are retained. `README.md` and this
file document the repository packaging and its scope. No license, DOI, formal
software release, or manuscript code-availability statement was added by this
import.
