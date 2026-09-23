"""Round-based (batch) HomTrim, and the round/additive error-bound comparison."""
import itertools, gudhi
from families import adjacency, conflict_neighbours

def rho_local(ew, nbr, e, p=2):
    """
    rho(e) using a precomputed adjacency.  p is the global degree bound: the
    certificate needs H~_j(A_e)=0 for -1 <= j <= p-1, so the link is expanded to
    dimension p.  p=None means the FULL certificate: expand the link completely
    and check every reduced degree, which certifies all global degrees.
    """
    xe = ew[e]; u, v = tuple(e)
    C = sorted((nbr.get(u, set()) & nbr.get(v, set())) - {u, v})
    if not C:
        return float("inf")
    alpha = {q: max(ew[frozenset((u, q))], ew[frozenset((v, q))]) for q in C}
    worst = max(0.0, min(alpha.values()) - xe)          # degree -1 bar
    st = gudhi.SimplexTree()
    for q in C: st.insert([q], float(alpha[q]))
    for q, r in itertools.combinations(C, 2):
        f = frozenset((q, r))
        if f in ew: st.insert([q, r], float(max(alpha[q], alpha[r], ew[f])))
    st.expansion(len(C) if p is None else p)
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    top = st.dimension() + 1 if p is None else p
    for q in range(0, top):
        bars = list(st.persistence_intervals_in_dimension(q))
        if q == 0:
            fin = [x for x in bars if x[1] != float("inf")]
            ess = [x for x in bars if x[1] == float("inf")]
            bars = fin + ess[1:]
        for b, d in bars:
            if d == float("inf"): return float("inf")
            if d > xe: worst = max(worst, d - max(b, xe))
    return worst

def batch_trim(ew, eps, p=2, cap_rounds=500):
    """
    Round-based trimming.  Each round: certify all survivors in the CURRENT
    complex, take a greedy independent set in the conflict graph, delete it all
    at once.  Cost of a round is the max rho in it (Theorem: batch deletion);
    cost of the run is the sum over rounds.
    """
    cur = dict(ew)
    rounds = []          # (size, max rho) per round
    all_rhos = []        # rho of every deleted edge, for the additive bound
    maxdeg = 0
    for _ in range(cap_rounds):
        nbr = adjacency(cur)
        cand = []
        for e in cur:
            r = rho_local(cur, nbr, e, p)
            if r <= eps: cand.append((e, r))
        if not cand: break
        if len(rounds) == 0:
            maxdeg = max((len(conflict_neighbours(cur, nbr, e)) for e, _ in cand),
                         default=0)
        chosen, blocked = [], set()
        for e, r in sorted(cand, key=lambda t: t[1]):
            if e in blocked: continue
            chosen.append((e, r))
            blocked |= conflict_neighbours(cur, nbr, e); blocked.add(e)
        S = {e for e, _ in chosen}
        rounds.append((len(S), max(r for _, r in chosen)))
        all_rhos.extend(r for _, r in chosen)
        cur = {k: v for k, v in cur.items() if k not in S}
    return cur, rounds, all_rhos, maxdeg

def summarise(label, ew, eps, p=2):
    cur, rounds, all_rhos, maxdeg = batch_trim(ew, eps, p)
    D = len(ew) - len(cur)
    if D == 0:
        print(f"{label:34s} m={len(ew):5d}  nothing certified"); return None
    round_bound = sum(mx for _, mx in rounds)
    add_bound   = sum(all_rhos)
    print(f"{label:34s} m={len(ew):5d} deleted={D:5d} ({100*D/len(ew):4.1f}%)  "
          f"rounds={len(rounds):3d}  conflict-deg={maxdeg:4d}  "
          f"round-bound={round_bound:7.4f}  additive={add_bound:9.4f}  "
          f"gain={add_bound/round_bound if round_bound>1e-12 else float('inf'):7.1f}x")
    return dict(m=len(ew), D=D, r=len(rounds), rb=round_bound, ab=add_bound, deg=maxdeg)
