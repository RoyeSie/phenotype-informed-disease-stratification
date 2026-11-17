# Phenotype-informed disease stratification

Portable R workflow for bootstrap-based feature selection, feature grouping,
representative-feature selection, and within-disease patient clustering.

## Scope

This repository contains the reusable **clustering framework**. It produces
subgroup assignments and subgroup-case/control input files for downstream
analyses. GWAS execution, LDSC heritability estimation, case-case GWAS, and PRS
training/evaluation are separate workflows and are not included in this version.

The pipeline scripts are preserved from the collaborator-oriented portable
implementation. General-purpose defaults and candidate solutions are not a
substitute for the disease-specific configurations reported in the manuscript.
No UK Biobank or Taiwan Biobank participant data are distributed here.

## Workflow

```text
Prepared numeric features + case/control labels
                    |
          Case/control-stratified bootstrap
                    |
       LASSO / elastic net / XGBoost feature selection
                    |
       Case-based SVD feature grouping + consistency assessment
                    |
           Representative-feature selection
                    |
           Case-only patient clustering
                    |
      Silhouette / Calinski-Harabasz / Davies-Bouldin
                    |
       Candidate subgroup assignments + GWAS input files
```

Bootstrap assesses feature selection and feature-grouping consistency.
It does not estimate patient-assignment stability.

## Requirements

- R and an **interactive R console or RStudio** session.
- Required packages: `data.table`, `glmnet`, `xgboost`, `doParallel`, `foreach`,
  `mclust`, `cluster`, `parallelDist`, `fastcluster`, `ggplot2`, `clusterCrit`.
- `Cairo` is optional; the standard R PNG device is the fallback.

From the repository root, check dependencies without starting an analysis:

```r
source("scripts/check_environment.R")
```

Install missing packages in your own R library before running the pipeline.
No script in this repository installs packages automatically.

## Input

Prepare a CSV in the local `input/` directory:

| Column | Required content |
| --- | --- |
| `f.eid` | Unique participant identifier |
| `phenotype` | `1` for cases, `0` for disease-free controls |
| Remaining columns | Finite numeric features, with imputation already completed |

Exclude metadata and identifiers from the feature columns. The original
portable bundle's `input/example.csv` is not distributed. Instead, generate an
explicitly artificial format example locally:

```r
source("examples/generate_synthetic_input.R")
generate_synthetic_input("input/synthetic_demo.csv")
```

The example has artificial identifiers and measurements and is not a clinical
dataset or a benchmark for recovering manuscript subgroups.

## Run

In an interactive R session, from the repository root:

```r
source("run_stage.R")
run_dir <- run_stage(
  input_file = "input/synthetic_demo.csv",
  stage = "all",
  n_cores = 1
)
```

Set `n_cores` explicitly to match your allocation. If omitted, the original
default uses detected logical cores minus two (minimum one). This is not
suitable as an automatic resource allocation policy on shared machines.

For a two-part run:

```r
run_dir <- run_stage(input_file = "input/Disease.csv",
                     stage = "part1", n_cores = 1)
run_stage(stage = "part2", run_dir = run_dir, n_cores = 1)
```

`part1` creates bootstrap indices and feature-selection outputs; `part2`
performs feature-grouping consistency, representative selection, and patient
clustering. After restarting R, source `run_stage.R` again and supply the
existing run directory. Preserve the input file and the complete part1 output.

Use `run_stage()` as the entry point. It intentionally rejects noninteractive
execution. Do not run `Rscript main.R`: some inherited modules execute work
when sourced noninteractively.

## Outputs

Each run writes to `results/<input-name>_<timestamp>_<PID>/`, including:

- Bootstrap feature-selection results and representative features.
- Feature-grouping consistency metrics and candidate rankings.
- Case-only normalized features and patient-clustering metric tables.
- Candidate case subgroup labels and subgroup-plus-control keep/phenotype files.
- `run_info.rds` and `run_status.txt` for stage bookkeeping.

Outputs contain participant-level information. Keep them in authorized storage;
do not upload them to this repository. A stage marked `COMPLETED` is an execution
record, not a scientific quality-control certificate. Review candidate choices
and the inherited failure-handling behavior described in the implementation notes.

## Documentation and checks

This repository is currently private. Its URL alone does not grant access;
GitHub access must be granted explicitly. For journal review without revealing
reviewer account identities, provide a frozen code ZIP through the journal's
submission system, subject to the editor's instructions. Keep participant data
out of both the repository and the review archive.

- [Detailed English guide](README_English.md)
- [Chinese guide](README_zh-TW.md)
- [Workflow, defaults, and implementation notes](docs/WORKFLOW.md)
- [Data handling](input/README.md)

Syntax and lightweight helper checks (no participant data or research analysis):

```bash
Rscript --vanilla tests/smoke_helpers.R
```

These checks do not validate the complete pipeline or establish compatibility
with every installed package version. Save `sessionInfo()`, inputs, settings,
and the chosen candidate configuration with each scientific run.
