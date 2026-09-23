"""Does the round count stay bounded as the graph grows?  That is the whole question."""
from families import *
from batchalg import summarise
EPS = 0.05

print("=== block_clique, block size 10, growing n ===")
for n in (60, 120, 240, 480):
    summarise(f"block_clique n={n} b=10", block_clique(n, 10, 0), EPS)

print("\n=== geometric kNN in 3D, k=8, growing n ===")
for n in (60, 120, 240, 480):
    summarise(f"geom_knn3 n={n} k=8", geom_knn(n, 8, 3, 0), EPS)

print("\n=== sparse_matrix, avg degree 12, growing n ===")
for n in (60, 120, 240, 480):
    summarise(f"sparse_matrix n={n} deg=12", sparse_matrix(n, 12, 0), EPS)
