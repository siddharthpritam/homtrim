# Reproducing the results in the paper

This is the shortest path from a clean checkout to the numbers in the paper.

## 1. Install dependencies

```bash
python3 -m pip install -r requirements.txt
```

A C++17 compiler is required for the trimming executable. The prototype in
`prototype/` additionally needs `gudhi`.

## 2. Smoke tests

```bash
bash scripts/run_trimming_smoke.sh
bash scripts/run_rsd_structure.sh
```

Expected behaviour: the C++ executable builds, the internal engine tests pass,
the trimming smoke profile writes CSV files under `results/trimming_smoke/`,
and the descriptor script writes CSV summaries under `results/rsd_structure/`.
Compare against `reference/` to check the build.

## 3. Which run produces which table

| Table | Run | Output |
|---|---|---|
| 1, deletion rounds | `python3 prototype/round_table.py` | printed to stdout |
| 2, value added over domination | `bash scripts/run_trimming_paper.sh` | `A_value_add_large_sparse_summary.csv` |
| 3, sparsity envelope | `bash scripts/run_trimming_paper.sh` | `D_sparsity_envelope_summary.csv` |
| 4, high-degree trim-only runs | `bash scripts/run_trimming_paper.sh` | `E_high_p_sparse_success_summary.csv` |
| 5, descriptor summaries | `python3 python/rsd_synthetic_descriptor_experiment.py` | `rsd_family_summaries.csv` |
| 6, descriptor classification | same run as Table 5 | `rsd_feature_set_accuracy.csv` |

The paper-scale suite also writes `B_scaling_n_points_*` and
`C_scaling_p_degree_*`, which are not reported in the paper, together with raw
job-level CSVs and `RUN_MANIFEST.json` recording the exact configuration of
each job.

## 4. Trimming experiments

Fast profile:

```bash
python3 python/run_paper_success_suite.py \
  --profile smoke --skip-ph --out-dir results/trimming_smoke
```

Paper-scale profile:

```bash
bash scripts/run_trimming_paper.sh
```

Useful flags: `--profile`, `--seeds`, `--skip-ph`, `--ph-timeout`,
`--trim-timeout`, `--count-simplices`, `--resume`. All runs use tolerance 0, so
every deletion is exact.

## 5. Descriptor experiment

```bash
python3 python/rsd_synthetic_descriptor_experiment.py \
  --out-dir results/rsd_structure --num-seeds 20
```

Optional: `--p 2`, `--no-plots`. It writes `rsd_family_summaries.csv`,
`rsd_family_aggregate.csv`, `rsd_feature_set_accuracy.csv`,
`rsd_classification_confusion.csv`, and three figures.

## 6. Deletion rounds (Section 6)

```bash
python3 prototype/round_table.py                  # Table 1
python3 prototype/single_pass_vs_exhaustive.py    # single pass against exhaustive rounds
python3 prototype/verify_round_bound.py           # certified bound vs measured bottleneck distance
python3 prototype/direct.py                       # chain-level check of the splitting lemma
```

## 7. Clean and rerun

```bash
bash scripts/clean_outputs.sh
bash scripts/run_trimming_smoke.sh
bash scripts/run_rsd_structure.sh
```

## Troubleshooting

The third-party headers needed by the build are vendored under `third_party/`;
nothing needs to be fetched.

If the descriptor script fails with a Matplotlib keyword error involving
`tick_labels`, use a Matplotlib version that supports either `labels` or
`tick_labels`; the script is written to accept both.

Timings depend on the machine. Edge counts, certified bounds and diagram
comparisons do not.
