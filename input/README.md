# Local inputs only

Place authorized local CSV inputs here. Required columns are `f.eid`,
`phenotype` (1 case / 0 control), and finite numeric features.

This directory's data files are excluded by `.gitignore`. That exclusion is a
safeguard, not authorization to upload data elsewhere. Results and intermediate
files also contain participant-level information and must remain local.

Use `examples/generate_synthetic_input.R` to create an artificial format example.
No source participant dataset is included.
