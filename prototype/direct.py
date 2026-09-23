"""
Direct check of the SPLITTING LEMMA at the chain level, over F_2, with no
persistence and no bottleneck distance involved.  This tests the algebra at its
source rather than through a downstream consequence.

Claim: for S independent,  dim H_k(K, K^{-S}) == sum_gamma dim H_k(K, K^{-gamma}).
"""
import itertools, random

def flag_simplices(n, edges, maxdim=8):
    """All cliques of the graph, as frozensets."""
    eset = set(edges)
    simps = [frozenset((v,)) for v in range(n)] + [frozenset(e) for e in edges]
    cur = [frozenset(e) for e in edges]
    while cur and len(next(iter(cur))) <= maxdim:
        nxt = set()
        for s in cur:
            for v in range(n):
                if v in s: continue
                if all(frozenset((v, u)) in eset for u in s):
                    nxt.add(s | {v})
        simps.extend(nxt); cur = list(nxt)
    return simps

def rank_f2(rows, ncols):
    """Rank over F_2 of a list of integer bitmasks."""
    rows = [r for r in rows if r]
    rank = 0; pivots = {}
    for r in rows:
        while r:
            b = r.bit_length() - 1
            if b in pivots: r ^= pivots[b]
            else: pivots[b] = r; rank += 1; break
    return rank

def rel_betti(simps, sub):
    """dim H_k(K, L) for all k, over F_2, where sub is the set of simplices of L."""
    rel = [s for s in simps if s not in sub]
    bydim = {}
    for s in rel: bydim.setdefault(len(s) - 1, []).append(s)
    idx = {k: {s: i for i, s in enumerate(v)} for k, v in bydim.items()}
    ranks = {}
    for k in sorted(bydim):
        if k - 1 not in idx: ranks[k] = 0; continue
        cols = []
        for s in bydim[k]:
            m = 0
            for v in s:
                t = s - {v}
                if t in idx[k - 1]: m |= 1 << idx[k - 1][t]
            cols.append(m)
        ranks[k] = rank_f2(cols, len(bydim[k - 1]))
    betti = {}
    for k in sorted(bydim):
        betti[k] = len(bydim[k]) - ranks.get(k, 0) - ranks.get(k + 1, 0)
    return betti

def sub_of(simps, S):
    """Simplices of K^{-S}: those containing no element of S."""
    return {s for s in simps if not any(g <= s for g in S)}

def check(n, edges, S):
    simps = flag_simplices(n, edges)
    lhs = rel_betti(simps, sub_of(simps, S))
    rhs = {}
    for g in S:
        for k, b in rel_betti(simps, sub_of(simps, {g})).items():
            rhs[k] = rhs.get(k, 0) + b
    keys = set(lhs) | set(rhs)
    return all(lhs.get(k, 0) == rhs.get(k, 0) for k in keys), lhs, rhs

def independent(edges, S):
    eset = set(edges)
    for a, b in itertools.combinations(S, 2):
        verts = a | b
        if all(frozenset(p) in eset for p in itertools.combinations(sorted(verts), 2)):
            return False
    return True
