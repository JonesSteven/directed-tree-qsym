"""Reference (slow, exact) implementations used to test src/fp.c.

Conventions match src/fp.c: an edge (u, v) means u -> v, i.e. u < v in the
poset; a colouring k has an ascent on (u, v) when k(u) < k(v).
"""
from itertools import permutations, product
from fractions import Fraction

P = (1 << 61) - 1
MASK64 = (1 << 64) - 1
NPTS = 2


# ---------------------------------------------------------------- RNG (= fp.c)
def _splitmix(state):
    state = (state + 0x9E3779B97F4A7C15) & MASK64
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return state, z ^ (z >> 31)


def points(n, seed):
    """The NPTS evaluation points (x_1..x_n, t) that fp.c uses for this seed."""
    s = seed
    pts = []
    for _ in range(NPTS):
        xs = []
        for _ in range(n + 1):  # n x-values then t
            while True:
                s, z = _splitmix(s)
                v = z & P
                if v != 0 and v != P:
                    break
            xs.append(v)
        pts.append((xs[:n], xs[n]))
    return pts


# ------------------------------------------------- exact monomial expansions
def expansions(n, edges):
    """Exact M-basis expansions of Kbar_P and X_G for a digraph on 0..n-1.

    Returns (K, X): dicts composition(tuple) -> {t_power: coefficient}.
    Only 'packed' colourings (image = {0..k-1}) contribute to M_alpha.
    """
    K, X = {}, {}
    for col in product(range(n), repeat=n):
        k = max(col) + 1
        sizes = [0] * k
        for c in col:
            sizes[c] += 1
        if 0 in sizes:
            continue
        alpha = tuple(sizes)
        proper, strict, asc = True, True, 0
        for u, v in edges:
            if col[u] == col[v]:
                proper = False
                strict = False
                break
            if col[u] < col[v]:
                asc += 1
            else:
                strict = False
        if not proper:
            continue
        d = X.setdefault(alpha, {})
        d[asc] = d.get(asc, 0) + 1
        if strict:
            K[alpha] = K.get(alpha, 0) + 1
    return {a: {0: c} for a, c in K.items()}, X


def eval_M(alpha, xs):
    """M_alpha(x_1..x_m) mod P by DP over variables."""
    k = len(alpha)
    dp = [1] + [0] * k  # dp[j] = sum over choices of first j parts
    for x in xs:
        for j in range(k, 0, -1):
            dp[j] = (dp[j] + dp[j - 1] * pow(x, alpha[j - 1], P)) % P
    return dp[k]


def eval_expansion(exp, xs, t):
    tot = 0
    for alpha, poly in exp.items():
        coef = sum(c * pow(t, e, P) for e, c in poly.items()) % P
        tot = (tot + coef * eval_M(alpha, xs)) % P
    return tot


# ----------------------------------------------------------- tree utilities
def edges_from_parent(par, mask):
    """par: list of length n, 1-indexed parents (par[0] == 0). Returns 0-indexed edges."""
    n = len(par)
    edges = []
    for i in range(2, n + 1):
        p = par[i - 1]
        if (mask >> (i - 2)) & 1:
            edges.append((i - 1, p - 1))  # i -> par
        else:
            edges.append((p - 1, i - 1))  # par -> i
    return edges


def canon_digraph(n, edges):
    """Canonical form of a small digraph by brute force over permutations."""
    best = None
    for perm in permutations(range(n)):
        e = tuple(sorted((perm[u], perm[v]) for u, v in edges))
        if best is None or e < best:
            best = e
    return best


def canon_oriented_tree(n, edges):
    """Canonical code of an oriented tree (AHU at the centre, with edge directions)."""
    adj = {v: [] for v in range(n)}
    for u, v in edges:
        adj[u].append((v, "+"))  # u -> v seen from u: outgoing
        adj[v].append((u, "-"))
    # find centre(s)
    deg = {v: len(adj[v]) for v in range(n)}
    leaves = [v for v in range(n) if deg[v] <= 1]
    remaining = n
    removed = set()
    while remaining > 2:
        nxt = []
        for l in leaves:
            removed.add(l)
            remaining -= 1
            for w, _ in adj[l]:
                if w not in removed:
                    deg[w] -= 1
                    if deg[w] == 1:
                        nxt.append(w)
        leaves = nxt
    centres = [v for v in range(n) if v not in removed]

    def code(v, parent):
        kids = sorted(d + code(w, v) for w, d in adj[v] if w != parent)
        return "(" + "".join(kids) + ")"

    if len(centres) == 1:
        return code(centres[0], None)
    a, b = centres
    d_ab = next(d for w, d in adj[a] if w == b)
    d_ba = "-" if d_ab == "+" else "+"
    return min(d_ab + code(a, b) + code(b, a), d_ba + code(b, a) + code(a, b))


# ------------------------------------------------------- OEIS A000238 count
def oriented_tree_counts(N):
    """a(1..N): oriented trees with n nodes, from A(x) = R(x) - R(x)^2,
    R(x) = x * exp(sum_k 2 R(x^k) / k) (rooted oriented trees, A000151)."""
    r = [0] * (N + 1)
    r[1] = 1
    # standard Euler-transform recurrence for R = x * EULER(2R)
    for m in range(1, N):
        s = 0
        for k in range(1, m + 1):
            ck = sum(d * 2 * r[d] for d in range(1, k + 1) if k % d == 0)
            s += ck * r[m - k + 1]
        r[m + 1] = Fraction(s, m)
    r = [int(v) for v in r]
    a = [0] * (N + 1)
    for n in range(1, N + 1):
        sq = sum(r[i] * r[n - i] for i in range(1, n))
        a[n] = r[n] - sq
    return a
