# Independent prototype

A small Python implementation, built on GUDHI, written to check the
deletion-rounds results of Section 6 against the C++ engine. It is deliberately
separate: two independently written programs agreeing is the evidence this
folder exists to provide.

```bash
python3 -m pip install gudhi
```

| Script | What it does |
|---|---|
| `round_table.py` | Table 1: exhaustive deletion rounds on three families at growing sizes, with the round bound and the additive bound |
| `single_pass_vs_exhaustive.py` | one pass over a greedy colouring against the exhaustive scheme: deletions, rounds and certified error |
| `verify_round_bound.py` | runs the full multi-round pipeline and compares the certified bound against the measured bottleneck distance |
| `direct.py` | chain-level check of the splitting lemma over F2 by Gaussian elimination, using no persistence code |
| `harness.py`, `families.py`, `batchalg.py` | complexes, diagrams, input families, local costs and the round-based algorithm |

Three traps worth knowing if you extend this code, each of which produced a
false counterexample before it was caught:

1. GUDHI's `bottleneck_distance` is sensitive to the order of the input points.
   Always pass sorted diagrams.
2. Keep infinite deaths as `float('inf')`. Substituting a large finite value is
   what triggers the ordering problem above.
3. A cost computed with degree bound `p` certifies global degrees `0..p` only,
   so any diagram comparison must be truncated to the same range. Comparing a
   `p`-truncated certificate against all degrees shows spurious violations.
