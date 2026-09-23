"""
Verification harness for the batch-deletion (scheduling order) conjecture.

Conjecture (independence => max, not sum):
  Let S be a set of generators such that NO simplex of K contains two distinct
  elements of S.  Then
      H_*(K, K^{-S})  ==  direct sum over gamma in S of  H_*(K, K^{-gamma})
  as persistence modules, hence
      d_B(Dgm(K), Dgm(K^{-S}))  <=  max_{gamma in S} rho(gamma)
  rather than the additive bound sum_{gamma in S} rho(gamma).

Setting: edge-filtered flag complexes.  Vertices at 0, edges at w(e),
cliques at the max of their edge weights.
"""
import itertools
import random

import gudhi

CAP = 2.0  # finite stand-in for an infinite death (weights live in [0,1])


# ---------------------------------------------------------------- complexes


def flag_tree(n, ew, maxdim=None):
    """
    Flag complex of the weighted graph (n vertices, ew: frozenset -> weight).

    maxdim=None expands fully, so the complex really is the flag complex and no
    truncation is applied.  Truncation matters: the join-pair identity
    H_k(e*A, (de)*A) = H~_{k-2}(A) is a statement about the FULL join, so a
    skeleton of the ambient complex paired with a full link is inconsistent.
    """
    st = gudhi.SimplexTree()
    for v in range(n):
        st.insert([v], 0.0)
    for e, w in ew.items():
        u, v = tuple(e)
        st.insert([u, v], float(w))
    st.expansion(n if maxdim is None else maxdim)
    return st


def diagram(st, maxdim):
    """
    Persistence diagram as a dict degree -> sorted list of (b, d).

    Two deliberate choices, both forced by a defect in gudhi 3.13.0:
      * infinite deaths are kept as float('inf') rather than replaced by a large
        finite cap -- gudhi handles genuine infinities correctly;
      * the bars are SORTED.  gudhi's bottleneck_distance is order-sensitive on
        finite point sets: the same five points returned 0.4704 unsorted and the
        correct 0.0564 sorted.  Sorting is not cosmetic here.
    """
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    out = {}
    for q in range(maxdim + 1):
        out[q] = sorted((float(b), float(d))
                        for b, d in st.persistence_intervals_in_dimension(q))
    return out


def bottleneck(d1, d2, maxdim):
    """Max over degrees of the bottleneck distance.  Inputs must be sorted."""
    worst = 0.0
    for q in range(maxdim + 1):
        a, b = sorted(d1.get(q, [])), sorted(d2.get(q, []))
        worst = max(worst, gudhi.bottleneck_distance(a, b))
    return worst


# ---------------------------------------------------------------- lower link


def lower_link(n, ew, e, linkdim=None):
    """
    Filtered lower link A_e(t) of the edge e in the flag filtration.

    A common neighbour q enters at  alpha(q) = max(w(uq), w(vq));
    an edge qr of the link enters at beta(qr) = max(alpha(q), alpha(r), w(qr)).
    Returns (SimplexTree, alpha) or (None, {}) when there are no common neighbours.
    """
    u, v = tuple(e)
    nbr = {x: set() for x in range(n)}
    for f in ew:
        a, b = tuple(f)
        nbr[a].add(b)
        nbr[b].add(a)
    common = sorted((nbr[u] & nbr[v]) - {u, v})
    if not common:
        return None, {}

    alpha = {q: max(ew[frozenset((u, q))], ew[frozenset((v, q))]) for q in common}
    st = gudhi.SimplexTree()
    for q in common:
        st.insert([q], float(alpha[q]))
    for q, r in itertools.combinations(common, 2):
        f = frozenset((q, r))
        if f in ew:
            st.insert([q, r], float(max(alpha[q], alpha[r], ew[f])))
    st.expansion(len(common) if linkdim is None else linkdim)
    return st, alpha


def rho(n, ew, e, p=None):
    """
    rho(e) = longest bar of the future obstruction module O^+_e, i.e. the reduced
    homology of the filtered lower link restricted to t >= w(e), in degrees
    -1 .. p-1.  Returns float('inf') if some bar never dies.
    """
    xe = ew[e]
    st, alpha = lower_link(n, ew, e, None if p is None else p)

    # degree -1: the link is empty until the first common neighbour arrives.
    if st is None:
        return float("inf")  # link empty forever
    first = min(alpha.values())
    worst = max(0.0, first - xe)

    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    top = st.dimension() + 1 if p is None else p
    for q in range(0, top):  # reduced degrees 0 .. top-1
        bars = st.persistence_intervals_in_dimension(q)
        if q == 0:
            # reduced H_0: drop exactly one essential bar (the complex is nonempty)
            finite = [(b, d) for b, d in bars if d != float("inf")]
            ess = [(b, d) for b, d in bars if d == float("inf")]
            bars = finite + ess[1:]
        for b, d in bars:
            if d == float("inf"):
                return float("inf")
            if d > xe:
                worst = max(worst, d - max(b, xe))
    return worst


# ---------------------------------------------------------------- conflicts


def conflict(n, ew, e, f):
    """
    True iff some simplex of the flag complex contains both e and f, i.e. iff
    the union of their vertex sets is a clique of the graph.
    """
    verts = set(e) | set(f)
    return all(frozenset(pr) in ew for pr in itertools.combinations(sorted(verts), 2))


def delete(ew, S):
    """K^{-S}: for edge generators in a flag complex, just drop those edges."""
    return {e: w for e, w in ew.items() if e not in S}


# ---------------------------------------------------------------- generation


def random_weighted_graph(n, m, seed, weights=None):
    rng = random.Random(seed)
    allpairs = list(itertools.combinations(range(n), 2))
    rng.shuffle(allpairs)
    chosen = allpairs[: min(m, len(allpairs))]
    return {frozenset(pr): (rng.random() if weights is None else weights())
            for pr in chosen}


def block_clique_graph(n, b, seed):
    """The paper's block-clique family: consecutive blocks of size b, complete inside."""
    rng = random.Random(seed)
    ew = {}
    for start in range(0, n, b):
        blk = list(range(start, min(start + b, n)))
        for pr in itertools.combinations(blk, 2):
            ew[frozenset(pr)] = rng.random()
    return ew
