# HomTrim

Certified homological trimming of filtered flag complexes.

HomTrim removes edges from a filtered flag complex before persistent homology is
computed. Every removal is certified from the filtered link of that edge alone:
either the persistence diagrams are unchanged, or the bottleneck error is
bounded by a quantity computed during the run.

This repository reproduces the computational results of:

> Siddharth Pritam. *Homological Trimming and Regularity of Filtrations via
> Local Obstruction Modules.* arXiv:XXXX.XXXXX, 2026.

It has three parts: the trimming experiments for edge-filtered flag complexes,
the regularity-slack descriptor experiment of the appendix, and a small
independent prototype used for the deletion-rounds results.

## Repository layout

```text
.
├── CMakeLists.txt / Makefile          # C++ build for ht_trim
├── include/ht/                        # C++ headers
├── src/                               # C++ implementation
├── python/
│   ├── run_paper_success_suite.py     # trimming experiment suite
│   ├── rsd_synthetic_descriptor_experiment.py
│   └── helper modules
├── scripts/
│   ├── run_trimming_smoke.sh          # fast sanity run, no PH timings
│   ├── run_trimming_paper.sh          # paper-scale trimming experiments
│   ├── run_rsd_structure.sh           # regularity-slack descriptor experiment
│   └── clean_outputs.sh
├── prototype/                         # independent Python prototype (Section 6)
├── tests/test_ht_trim_engine.py       # C++ engine smoke tests
├── third_party/                       # vendored headers, see THIRD_PARTY.md
├── reference/                         # small reference outputs
└── results/                           # generated locally; ignored by git
```

## Requirements

C++: a C++17 compiler (`g++`, `clang++`) and `make` or `cmake`.

Python:

```bash
python3 -m pip install -r requirements.txt
```

`ripser` is needed only for persistent-homology timing and verification jobs.
The trimming smoke test runs with `--skip-ph` and does not compute diagrams.
The prototype in `prototype/` additionally needs `gudhi`.

## Quick start

```bash
bash scripts/run_trimming_smoke.sh
bash scripts/run_rsd_structure.sh
```

The first builds the C++ binary, runs the engine tests, and executes the small
`smoke` profile; the second regenerates the descriptor tables and plots. Outputs
land in `results/`, and `reference/` holds small outputs from earlier runs to
compare against. Timings vary by machine; edge counts do not.

## Reproducing the paper

`REPRODUCIBILITY.md` gives the step-by-step path, including which run produces
which table. In short:

```bash
bash scripts/run_trimming_paper.sh                     # Tables 2, 3 and 4
python3 python/rsd_synthetic_descriptor_experiment.py \
  --out-dir results/rsd_structure --num-seeds 20       # Tables 5 and 6
python3 prototype/round_table.py                       # Table 1
```

All trimming runs use tolerance 0, so every deletion is exact and the trimmed
filtration has the same persistence diagrams as the input through the certified
degree.

## The prototype

`prototype/` is a small, independent Python implementation built on GUDHI,
written to check the deletion-rounds results of Section 6 against the C++
engine. It produces the round-count table and the single-pass comparison, and
it includes a chain-level check of the splitting lemma over F2 that uses no
persistence code at all. It is deliberately separate from the main
implementation: agreement between two independent programs is the evidence it
is there to provide. See `prototype/README.md`.

## Licence

MIT; see `LICENSE`. Vendored third-party headers keep their own licences, which
are listed in `THIRD_PARTY.md`.

## Citation

See `CITATION.cff`.
