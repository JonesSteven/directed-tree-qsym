/*
 * fp.c -- exact modular fingerprints of the strict P-partition enumerator
 * Kbar_P(x) and of Ellzey's chromatic quasisymmetric function X_G(x,t)
 * for every orientation of every free tree read from stdin.
 *
 * Input:  parent arrays as written by `gentreeg -q -p n` (1-indexed, root has
 *         parent 0, every parent precedes its children).
 * Orientation encoding: vertex i (2..n) has tree edge {i, par[i]}; bit (i-2)
 *         of `mask` is 0 for par[i] -> i, 1 for i -> par[i].
 *         An edge u -> v means u < v in the poset (u is covered by v).
 *
 * Kbar_P(x_1..x_n) = sum over f: V -> [n] with f(u) < f(v) for every edge u->v
 *                    of prod x_{f(v)}.
 * X_G(x_1..x_n, t) = sum over proper colourings k: V -> [n] of
 *                    t^{#edges u->v with k(u) < k(v)} prod x_{k(v)}.
 * Both are evaluated mod p = 2^61 - 1 at NPTS random points derived from
 * `seed`.  A homogeneous quasisymmetric function of degree n is determined by
 * its specialisation to n variables, so different fingerprints prove the
 * functions differ.
 *
 * Usage:
 *   fp n seed -t            text: "tree mask K_0 K_1 X_0 X_1" per orientation
 *   fp n seed outK outX     binary: per tree, orientations deduplicated by key;
 *                           record = {u64 key[2]; u32 tree; u32 mask}
 *   (tree ids are offset by env FP_TREE_BASE, default 0, and are multiplied
 *    by FP_TREE_STRIDE plus FP_TREE_RES so shards from `gentreeg n res/mod`
 *    get globally unique ids)
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t u64;
typedef uint32_t u32;
#define P ((u64)0x1FFFFFFFFFFFFFFFULL)
#define MAXN 24
#define NPTS 2

static inline u64 mulmod(u64 a, u64 b) {
    __uint128_t z = (__uint128_t)a * b;
    u64 r = (u64)(z & P) + (u64)(z >> 61);
    return r >= P ? r - P : r;
}
static inline u64 addmod(u64 a, u64 b) {
    u64 r = a + b;
    return r >= P ? r - P : r;
}

static u64 splitmix(u64 *s) {
    u64 z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static u64 rnd(u64 *s) {
    u64 v;
    do { v = splitmix(s) & P; } while (v == 0 || v == P);
    return v;
}

static int n;
static int par[MAXN + 1];
static u64 X[NPTS][MAXN], T[NPTS];
static int konly = 0;          /* env FP_KONLY: skip X_G (Kbar distinct implies X distinct) */
static u64 nbuckets = 1, bucket = 0; /* env FP_BUCKETS / FP_BUCKET: keep only key0 % B == b */

/* Evaluate both functions for one orientation at point q. */
static void eval(u32 mask, int q, u64 *outK, u64 *outX) {
    static u64 WK[MAXN + 1][MAXN], WX[MAXN + 1][MAXN];
    const u64 *x = X[q];
    const u64 t = T[q];
    for (int v = 1; v <= n; v++)
        for (int c = 0; c < n; c++) WK[v][c] = WX[v][c] = x[c];
    /* children have larger indices than parents: fold child into parent */
    for (int w = n; w >= 2; w--) {
        int v = par[w];
        int up = (mask >> (w - 2)) & 1; /* 0: v -> w, 1: w -> v */
        u64 preK[MAXN + 1], preX[MAXN + 1];
        preK[0] = preX[0] = 0;
        for (int c = 0; c < n; c++) {
            preK[c + 1] = addmod(preK[c], WK[w][c]);
            preX[c + 1] = konly ? 0 : addmod(preX[c], WX[w][c]);
        }
        if (konly) {
            for (int c = 0; c < n; c++)
                WK[v][c] = mulmod(WK[v][c], up ? preK[c] : addmod(preK[n], P - preK[c + 1]));
            continue;
        }
        u64 totX = preX[n];
        for (int c = 0; c < n; c++) {
            /* colour of v is c; sums over colours c' of w */
            u64 belowK = preK[c], aboveK = addmod(preK[n], P - preK[c + 1]);
            u64 belowX = preX[c], aboveX = addmod(totX, P - preX[c + 1]);
            u64 sK, sX;
            if (!up) { /* v -> w : need f(w) > f(v); ascent if k(w) > k(v) */
                sK = aboveK;
                sX = addmod(mulmod(t, aboveX), belowX);
            } else {   /* w -> v : need f(w) < f(v); ascent if k(w) < k(v) */
                sK = belowK;
                sX = addmod(aboveX, mulmod(t, belowX));
            }
            WK[v][c] = mulmod(WK[v][c], sK);
            WX[v][c] = mulmod(WX[v][c], sX);
        }
    }
    u64 k = 0, xx = 0;
    for (int c = 0; c < n; c++) { k = addmod(k, WK[1][c]); xx = addmod(xx, WX[1][c]); }
    *outK = k;
    *outX = xx;
}

typedef struct { u64 key[2]; u32 tree; u32 mask; } rec;

static int cmprec(const void *a, const void *b) {
    const rec *x = a, *y = b;
    if (x->key[0] != y->key[0]) return x->key[0] < y->key[0] ? -1 : 1;
    if (x->key[1] != y->key[1]) return x->key[1] < y->key[1] ? -1 : 1;
    return 0;
}

static size_t dedup_write(rec *r, size_t m, FILE *f) {
    qsort(r, m, sizeof(rec), cmprec);
    size_t out = 0;
    for (size_t i = 0; i < m; i++) {
        if (i > 0 && cmprec(&r[i], &r[i - 1]) == 0) continue;
        if (r[i].key[0] % nbuckets != bucket) continue;
        fwrite(&r[i], sizeof(rec), 1, f);
        out++;
    }
    return out;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: fp n seed -t | fp n seed outK outX\n");
        return 2;
    }
    n = atoi(argv[1]);
    u64 seed = strtoull(argv[2], NULL, 10);
    int text = strcmp(argv[3], "-t") == 0;
    if (n < 2 || n > MAXN) { fprintf(stderr, "n out of range\n"); return 2; }
    u64 s = seed;
    for (int q = 0; q < NPTS; q++) {
        for (int c = 0; c < n; c++) X[q][c] = rnd(&s);
        T[q] = rnd(&s);
    }
    konly = getenv("FP_KONLY") != NULL;
    if (getenv("FP_BUCKETS")) nbuckets = strtoull(getenv("FP_BUCKETS"), NULL, 10);
    if (getenv("FP_BUCKET")) bucket = strtoull(getenv("FP_BUCKET"), NULL, 10);
    u32 stride = getenv("FP_TREE_STRIDE") ? (u32)atol(getenv("FP_TREE_STRIDE")) : 1;
    u32 res = getenv("FP_TREE_RES") ? (u32)atol(getenv("FP_TREE_RES")) : 0;

    FILE *fK = NULL, *fX = NULL;
    if (!text) {
        fK = fopen(argv[3], "wb");
        fX = fopen(argv[4], "wb");
        if (!fK || !fX) { perror("fopen"); return 1; }
    }
    u32 norient = 1u << (n - 1);
    rec *rk = text ? NULL : malloc(sizeof(rec) * norient);
    rec *rx = text ? NULL : malloc(sizeof(rec) * norient);

    char line[1024];
    u32 local = 0;
    unsigned long long nK = 0, nX = 0, total = 0;
    while (fgets(line, sizeof line, stdin)) {
        char *p = line;
        int cnt = 0;
        for (int i = 1; i <= n; i++) {
            long v = strtol(p, &p, 10);
            par[i] = (int)v;
            cnt++;
        }
        if (cnt != n || par[1] != 0) { fprintf(stderr, "bad line: %s", line); return 1; }
        for (int i = 2; i <= n; i++)
            if (par[i] < 1 || par[i] >= i) { fprintf(stderr, "parent order violated\n"); return 1; }
        u32 tree = local * stride + res;
        for (u32 mask = 0; mask < norient; mask++) {
            u64 k[NPTS], x[NPTS];
            for (int q = 0; q < NPTS; q++) eval(mask, q, &k[q], &x[q]);
            if (text) {
                printf("%u %u", tree, mask);
                for (int q = 0; q < NPTS; q++) printf(" %llu", (unsigned long long)k[q]);
                for (int q = 0; q < NPTS; q++) printf(" %llu", (unsigned long long)x[q]);
                printf("\n");
            } else {
                rk[mask] = (rec){{k[0], k[1]}, tree, mask};
                rx[mask] = (rec){{x[0], x[1]}, tree, mask};
            }
        }
        if (!text) {
            nK += dedup_write(rk, norient, fK);
            if (!konly) nX += dedup_write(rx, norient, fX);
        }
        total += norient;
        local++;
    }
    if (!text) {
        fclose(fK);
        fclose(fX);
        fprintf(stderr, "trees=%u orientations=%llu distinctK_within_trees=%llu distinctX_within_trees=%llu\n",
                local, total, nK, nX);
    }
    return 0;
}
