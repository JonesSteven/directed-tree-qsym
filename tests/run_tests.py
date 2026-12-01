"""Validation suite for src/fp.c.  Run: python3 -I tests/run_tests.py  (from repo root)

1. A000238 formula gives the known initial terms.
2. Example 2.2 of Aval-Djenabou-McNamara is reproduced by the brute-force oracle.
3. fp.c's fingerprints equal the exact M-expansions evaluated at the same points,
   for every orientation of every tree with n <= 7.
4. For n <= 8: fingerprints are isomorphism-invariant, and the number of distinct
   fingerprints equals the number of isomorphism classes (canonical codes) = A000238(n).
5. Positive control: among all DAGs on 5 vertices, the oracle finds non-isomorphic
   pairs with equal X (the paper's Figure 1.1 says these exist), and the same is
   detected by comparing fingerprints computed from the oracle.
"""
import os
import subprocess
import sys
from itertools import product

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import qsym  # noqa: E402

FP = os.path.join(ROOT, "build", "fp")
SEED = 20261130


def trees(n):
    out = subprocess.run(["gentreeg", "-q", "-p", str(n)], capture_output=True, text=True, check=True).stdout
    return [list(map(int, l.split())) for l in out.splitlines() if l.strip()]


def fp_text(n, seed=SEED):
    out = subprocess.run(f"gentreeg -q -p {n} | {FP} {n} {seed} -t", shell=True,
                         capture_output=True, text=True, check=True).stdout
    rows = []
    for l in out.splitlines():
        a = list(map(int, l.split()))
        rows.append((a[0], a[1], tuple(a[2:4]), tuple(a[4:6])))
    return rows


def ok(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        sys.exit(1)


def test_a000238():
    known = [0, 1, 1, 3, 8, 27, 91, 350, 1376, 5743, 24635, 108968, 492180, 2266502, 10598452, 50235931]
    a = qsym.oriented_tree_counts(15)
    ok(a == known, f"A000238 formula: {a[1:]}")


def test_example_2_2():
    # orientation 0 -> 1 <- 2 ; paper: (2+2t+2t^2) M111 + t^2 M21 + M12
    K, X = qsym.expansions(3, [(0, 1), (2, 1)])
    ok(X == {(1, 1, 1): {0: 2, 1: 2, 2: 2}, (2, 1): {2: 1}, (1, 2): {0: 1}},
       f"Example 2.2 reproduced for 0->1<-2: {X}")
    ok(K == {(1, 1, 1): {0: 2}, (2, 1): {0: 1}}, f"Kbar = top t-coefficient: {K}")


def test_dp_vs_bruteforce(nmax=7):
    for n in range(2, nmax + 1):
        pts = qsym.points(n, SEED)
        ts = trees(n)
        rows = fp_text(n)
        ok(len(rows) == len(ts) << (n - 1), f"n={n}: fp emitted {len(rows)} orientations")
        bad = 0
        for tree, mask, kf, xf in rows:
            edges = qsym.edges_from_parent(ts[tree], mask)
            K, X = qsym.expansions(n, edges)
            for q, (xs, t) in enumerate(pts):
                if qsym.eval_expansion(K, xs, t) != kf[q] or qsym.eval_expansion(X, xs, t) != xf[q]:
                    bad += 1
        ok(bad == 0, f"n={n}: DP fingerprints == exact M-expansions at both points ({len(rows)} orientations)")


def test_classes(nmax=8):
    a = qsym.oriented_tree_counts(nmax)
    for n in range(2, nmax + 1):
        ts = trees(n)
        by_canon = {}
        for tree, mask, kf, xf in fp_text(n):
            c = qsym.canon_oriented_tree(n, qsym.edges_from_parent(ts[tree], mask))
            by_canon.setdefault(c, set()).add((kf, xf))
        invariant = all(len(v) == 1 for v in by_canon.values())
        kd = {next(iter(v))[0] for v in by_canon.values()}
        xd = {next(iter(v))[1] for v in by_canon.values()}
        ok(invariant and len(by_canon) == a[n] == len(kd) == len(xd),
           f"n={n}: classes={len(by_canon)} A000238={a[n]} distinctK={len(kd)} distinctX={len(xd)} iso-invariant={invariant}")


def test_canon_vs_bruteforce(nmax=6):
    for n in range(2, nmax + 1):
        ts = trees(n)
        pairs = set()
        for par in ts:
            for mask in range(1 << (n - 1)):
                e = qsym.edges_from_parent(par, mask)
                pairs.add((qsym.canon_oriented_tree(n, e), qsym.canon_digraph(n, e)))
        a = {p[0] for p in pairs}
        b = {p[1] for p in pairs}
        ok(len(a) == len(b) == len(pairs), f"n={n}: AHU canonical code agrees with brute-force canonical form ({len(a)} classes)")


def test_positive_control():
    n = 5
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    reps = {}
    for assign in product((0, 1, 2), repeat=len(pairs)):
        edges = []
        for (i, j), a in zip(pairs, assign):
            if a == 1:
                edges.append((i, j))
            elif a == 2:
                edges.append((j, i))
        # keep only acyclic: since all edges i->j with i<j are acyclic only if ... check via DFS
        if not _acyclic(n, edges):
            continue
        c = qsym.canon_digraph(n, edges)
        reps.setdefault(c, edges)
    pts = qsym.points(n, SEED)
    byX, byFP = {}, {}
    for c, edges in reps.items():
        _, X = qsym.expansions(n, edges)
        key = tuple(sorted((a, tuple(sorted(p.items()))) for a, p in X.items()))
        byX.setdefault(key, []).append(c)
        fpk = tuple(qsym.eval_expansion(X, xs, t) for xs, t in pts)
        byFP.setdefault(fpk, []).append(c)
    coll = [v for v in byX.values() if len(v) > 1]
    coll_fp = [v for v in byFP.values() if len(v) > 1]
    ok(len(coll) > 0 and sorted(map(sorted, coll)) == sorted(map(sorted, coll_fp)),
       f"positive control: {len(reps)} DAGs on 5 vertices, {len(coll)} groups of non-isomorphic DAGs with equal X; "
       f"fingerprints find exactly the same groups")


def _acyclic(n, edges):
    indeg = [0] * n
    out = [[] for _ in range(n)]
    for u, v in edges:
        out[u].append(v)
        indeg[v] += 1
    stack = [v for v in range(n) if indeg[v] == 0]
    seen = 0
    while stack:
        u = stack.pop()
        seen += 1
        for v in out[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                stack.append(v)
    return seen == n


if __name__ == "__main__":
    test_a000238()
    test_example_2_2()
    test_canon_vs_bruteforce()
    test_dp_vs_bruteforce()
    test_classes()
    test_positive_control()
    print("ALL TESTS PASSED")
