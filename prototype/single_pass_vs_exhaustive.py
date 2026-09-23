"""
Check of my own claim 'r <= Delta_c + 1 for a complete run'.
Greedy colouring bounds the rounds of ONE pass over a FIXED candidate set.
The exhaustive dynamic scheme recertifies after each round, and rho is not
monotone under deletion, so new candidates can appear: its round count is not
covered by the colouring bound.  Compare:
  single pass : colour the conflict graph of the candidates certified in K,
                then process colour classes in order, recertifying each class in
                the current complex and deleting its still-certified members;
  exhaustive  : repeat {certify all, take a maximal independent set, delete}.
"""
from families import *
from batchalg import rho_local, batch_trim

def single_pass(ew, eps=0.05, p=2):
    nbr = adjacency(ew)
    cand = {e: rho_local(ew, nbr, e, p) for e in ew}
    cand = {e: r for e, r in cand.items() if r <= eps}
    # greedy colouring of the conflict graph restricted to candidates
    colour = {}
    for e in sorted(cand, key=lambda x: cand[x]):
        used = {colour[f] for f in conflict_neighbours(ew, nbr, e) if f in colour}
        c = 0
        while c in used: c += 1
        colour[e] = c
    ncol = 1 + max(colour.values()) if colour else 0
    degmax = max((len([f for f in conflict_neighbours(ew, nbr, e) if f in cand])
                  for e in cand), default=0)
    cur = dict(ew); bound = 0.0; deleted = 0
    for c in range(ncol):
        nb = adjacency(cur)
        cls = [e for e in colour if colour[e] == c and e in cur]
        ok = [(e, rho_local(cur, nb, e, p)) for e in cls]
        ok = [(e, r) for e, r in ok if r <= eps]
        if ok:
            bound += max(r for _, r in ok); deleted += len(ok)
            S = {e for e, _ in ok}
            cur = {k: v for k, v in cur.items() if k not in S}
    return deleted, ncol, degmax, bound

for lab, ew in (("block_clique n=480 b=10", block_clique(480, 10, 0)),
                ("geom_knn3   n=480 k=8 ", geom_knn(480, 8, 3, 0)),
                ("sparse_mat  n=480 d=12", sparse_matrix(480, 12, 0))):
    d1, r1, deg, b1 = single_pass(ew)
    cur, rounds, rh, _ = batch_trim(ew, 0.05, p=2)
    d2, r2, b2 = len(ew) - len(cur), len(rounds), sum(m for _, m in rounds)
    print(f"{lab}: single pass  deleted={d1:5d} rounds={r1:3d} (<= Delta_c+1 = {deg+1:3d}) bound={b1:.3f}")
    print(f"{' '*len(lab)}  exhaustive   deleted={d2:5d} rounds={r2:3d}  bound={b2:.3f}   additive={sum(rh):.3f}")
