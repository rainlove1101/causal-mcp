# Tutorial: Batch Gene-Disease Validation

The v2 benchmark uses a tab-separated input table.

Starter file:

```text
benchmark/datasets/gene_disease_pairs.tsv
```

Required columns:

```text
pair_id
gene
exposure_type
exposure_dataset
outcome_trait
outcome_dataset
population
expected_direction
known_drug
positive_control
notes
```

For v2 development, rows with `TBD_` datasets are placeholders. Replace them with real pQTL/eQTL/mQTL IDs before publication benchmarking.

