"""The paper's three input families, plus a local conflict-neighbourhood routine."""
import itertools, random, math

def geom_knn(n, k, d, seed):
    """Symmetrised k-NN graph on n uniform points in [0,1]^d, Euclidean weights."""
    rng = random.Random(seed)
    pts = [tuple(rng.random() for _ in range(d)) for _ in range(n)]
    def dist(a, b): return math.sqrt(sum((x-y)**2 for x, y in zip(a, b)))
    ew = {}
    for i in range(n):
        ds = sorted(((dist(pts[i], pts[j]), j) for j in range(n) if j != i))[:k]
        for w, j in ds:
            ew[frozenset((i, j))] = w
    return ew

def sparse_matrix(n, avg_deg, seed, clique_size=5):
    """Non-geometric sparse weighted graph with planted local cliques."""
    rng = random.Random(seed)
    target = n * avg_deg // 2
    ew = {}
    guard = 0
    while len(ew) < target * 0.75 and guard < 100000:
        guard += 1
        blk = rng.sample(range(n), min(clique_size, n))
        for pr in itertools.combinations(sorted(blk), 2):
            ew.setdefault(frozenset(pr), rng.random())
    allp = list(itertools.combinations(range(n), 2))
    rng.shuffle(allp)
    for pr in allp:
        if len(ew) >= target: break
        ew.setdefault(frozenset(pr), rng.random())
    return ew

def block_clique(n, b, seed):
    rng = random.Random(seed)
    ew = {}
    for s in range(0, n, b):
        blk = list(range(s, min(s + b, n)))
        for pr in itertools.combinations(blk, 2):
            ew[frozenset(pr)] = rng.random()
    return ew

def adjacency(ew):
    nbr = {}
    for f in ew:
        a, b = tuple(f)
        nbr.setdefault(a, set()).add(b)
        nbr.setdefault(b, set()).add(a)
    return nbr

def conflict_neighbours(ew, nbr, e):
    """
    Edges f such that some simplex contains both e and f, i.e. V(e) u V(f) is a
    clique.  Writing C for the common neighbours of the endpoints of e, these are
    exactly {ux : x in C}, {vx : x in C}, and the edges of G[C].  So the conflict
    degree is 2|C| + |E(G[C])| -- a LOCAL quantity, over the same neighbourhood
    the certificate itself is computed in.
    """
    u, v = tuple(e)
    C = (nbr.get(u, set()) & nbr.get(v, set())) - {u, v}
    out = set()
    for x in C:
        out.add(frozenset((u, x)))
        out.add(frozenset((v, x)))
    for x, y in itertools.combinations(sorted(C), 2):
        f = frozenset((x, y))
        if f in ew: out.add(f)
    out.discard(e)
    return out
