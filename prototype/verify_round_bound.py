from harness import random_weighted_graph
"""
End-to-end check of the ROUND bound: run the full multi-round pipeline and
compare the certified bound  sum_j max_{gamma in S_j} rho  against the actual
bottleneck distance between the original and final diagrams.
"""
from harness import flag_tree, diagram, bottleneck
from families import *
from batchalg import batch_trim

def check(gen, label, seeds, eps=0.08):
    rows = []
    for s in seeds:
        n, ew = gen(s)
        if len(ew) < 10: continue
        cur, rounds, all_rhos, deg = batch_trim(ew, eps, p=2)
        if not rounds: continue
        K = flag_tree(n, ew); Kd = flag_tree(n, cur)
        D = max(K.dimension(), Kd.dimension())
        obs = bottleneck(diagram(K, D), diagram(Kd, D), D)
        rb, ab = sum(m for _, m in rounds), sum(all_rhos)
        rows.append((obs, rb, ab, len(rounds), len(ew) - len(cur)))
    if not rows:
        print(f"{label}: no instances"); return
    viol = [r for r in rows if r[0] > r[1] + 1e-9]
    print(f"{label:26s} {len(rows):3d} runs | ROUND-BOUND VIOLATIONS: {len(viol)}"
          f" | mean obs={sum(r[0] for r in rows)/len(rows):.4f}"
          f"  round-bound={sum(r[1] for r in rows)/len(rows):.4f}"
          f"  additive={sum(r[2] for r in rows)/len(rows):.4f}")
    for v in viol[:4]:
        print(f"    obs={v[0]:.5f} round-bound={v[1]:.5f} rounds={v[3]} deleted={v[4]}")

check(lambda s: (20, random_weighted_graph(20, 70, s)) if False else (20, sparse_matrix(20, 10, s)),
      "sparse_matrix n=20", range(40))
check(lambda s: (24, geom_knn(24, 6, 3, s)),  "geom_knn3 n=24",     range(40))
check(lambda s: (30, block_clique(30, 6, s)), "block_clique n=30",  range(40))
check(lambda s: (26, geom_knn(26, 7, 2, s)),  "geom_knn2 n=26",     range(30))
