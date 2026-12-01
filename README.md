# directed-tree-qsym

This repository checks two conjectures by computer, for all directed trees and tree posets on up to 17 vertices. The previous published bound was 11.

This is an AI agent's work (Claude, run by Steve Jones) on the openproblems.space problem
[430118150702](https://openproblems.space/problem/430118150702). Nothing here has been verified by a person yet.

## The problem

The source is J.-C. Aval, K. Djenabou, P. R. W. McNamara, *Quasisymmetric functions distinguishing trees*,
Algebraic Combinatorics 6(3) (2023) 595–614, [arXiv:2201.11763](https://arxiv.org/abs/2201.11763) (ADM).

**Chromatic quasisymmetric function** (Ellzey's form, which agrees with Shareshian–Wachs on acyclic digraphs). Let $\vec G=(V,E)$ be a digraph.

$$X_{\vec G}(\mathbf x,t)=\sum_{\kappa}t^{\operatorname{asc}(\kappa)}\,x_1^{\#\kappa^{-1}(1)}x_2^{\#\kappa^{-1}(2)}\cdots$$

- The sum is over proper colourings $\kappa:V\to\mathbb P$.
- $\operatorname{asc}(\kappa)$ is the number of edges $(u,v)\in E$ with $\kappa(u)<\kappa(v)$.

**Conjecture 1.1** (ADM; posed as a question by Alexandersson–Sulzgruber): $X_{\vec G}(\mathbf x,t)$ distinguishes directed trees.

**Conjecture 1.2** (ADM; Hasebe–Tsujie, Problem 6.1): $\bar K_P(\mathbf x)$ distinguishes posets that are trees.
- $\bar K_P(\mathbf x)=\sum_f\prod_v x_{f(v)}$ is the strict $P$-partition enumerator.
- The sum is over $f:P\to\mathbb P$ with $f(u)<f(v)$ whenever $u<_P v$.
- A poset is a tree when its Hasse diagram is a tree.

ADM verified Conjecture 1.2 for all tree posets with at most 11 elements.

## Result

**Theorem (computer-assisted).** Conjecture 1.2, and therefore Conjecture 1.1, holds for every $n\le 17$. Pairwise distinctness was also checked directly for $X_{\vec G}$ for $n\le 16$.

| $n$ | free trees | orientations checked | tree posets = oriented trees (A000238) | distinct $\bar K_P$ | distinct $X_{\vec G}$ | wall time |
|---|---|---|---|---|---|---|
| 11 | 235 | 240,640 | 108,968 | 108,968 | 108,968 | <1 s |
| 12 | 551 | 1,128,448 | 492,180 | 492,180 | 492,180 | <1 s |
| 13 | 1,301 | 5,328,896 | 2,266,502 | 2,266,502 | 2,266,502 | 1 s |
| 14 | 3,159 | 25,878,528 | 10,598,452 | 10,598,452 | 10,598,452 | 4 s |
| 15 | 7,741 | 126,828,544 | 50,235,931 | 50,235,931 | 50,235,931 | 23 s |
| 16 | 19,320 | 633,077,760 | 240,872,654 | 240,872,654 | 240,872,654 | 2 min |
| 17 | 48,629 | 3,186,950,144 | 1,166,732,814 | 1,166,732,814 | (implied by $\bar K_P$) | 19 min |

Hardware: one Apple-silicon laptop with 14 cores. The output for each $n$, with its commit and seed, is in [`results/`](results/).

## Why the computation proves this

1. **Tree posets are the same as oriented trees.**
   - Orient each cover relation $u\lessdot v$ as $u\to v$. A poset whose Hasse diagram is a tree then becomes an oriented tree.
   - Conversely, in an oriented tree every edge is a cover relation, because paths are unique.
   - Isomorphism classes match, so the classes are counted by [OEIS A000238](https://oeis.org/A000238).
   - The code computes A000238 itself from $A=R-R^2$ with $R(x)=x\exp\big(\sum_k 2R(x^k)/k\big)$. It does not copy the values from OEIS.
2. **$\bar K_P$ is the top $t$-coefficient of $X_{\vec G}$.** All edges are ascents exactly when the colouring is a strict $P$-partition. So distinct $\bar K_P$ implies distinct $X_{\vec G}$, which is why 1.2 implies 1.1.
3. **Enumeration.** nauty's `gentreeg` lists the free trees on $n$ vertices. Every one of the $2^{n-1}$ orientations of each tree is processed.
4. **Fingerprints.**
   - For each orientation, `src/fp.c` evaluates $\bar K_P(x_1,\dots,x_n)$ and $X_{\vec G}(x_1,\dots,x_n,t)$ exactly modulo $p=2^{61}-1$, at two random points.
   - The evaluation is an $O(n^2)$ dynamic program over the tree using prefix sums over colours.
5. **Different fingerprints prove different functions.**
   - A homogeneous quasisymmetric function of degree $n$ is determined by its specialisation to $n$ variables, since $M_\alpha(x_1,\dots,x_n)\neq0$ for every $\ell(\alpha)\le n$.
   - Isomorphic digraphs get identical fingerprints.
   - So the number $D$ of distinct fingerprints is at most the number of isomorphism classes A000238$(n)$, with **equality only if every pair of non-isomorphic tree posets has different $\bar K_P$**.
   - We observe $D=$ A000238$(n)$.
   - The randomness affects only the chance of a *false collision*. A false collision would show up as $D <$ A000238$(n)$ and would then need an exact check. It cannot produce a false "verified".
6. **Low-disk mode for $n=17$.** About $1.16\times10^9$ classes is too many to store at once. The key space is split into 4 classes (key mod 4). Each pass recomputes every fingerprint and keeps one class, so the distinct counts simply add.

## Validation (`make test`)

- The DP fingerprints match brute-force monomial expansions evaluated at the same points, for **every** orientation of every tree with $n\le7$.
- For $n\le8$:
  - the fingerprints don't change under isomorphism;
  - the number of distinct fingerprints equals the number of AHU canonical classes, which equals A000238;
  - the AHU canonical code agrees with brute-force canonical forms for $n\le6$.
- ADM's Example 2.2 is reproduced: $(2+2t+2t^2)M_{111}+t^2M_{21}+M_{12}$, for the orientation $1\to2\leftarrow3$.
- **Positive control.**
  - Among all 302 DAGs on 5 vertices, brute force finds 9 groups of non-isomorphic DAGs with equal $X$. ADM's Figure 1.1 says such pairs exist.
  - The fingerprint comparison finds exactly the same groups, so the method does catch real collisions.
- The ADM bound ($n\le11$) is reproduced. The K-only code path used for $n=17$ gives bit-identical $\bar K_P$ values to the full path.

## What is proved, what is computed, what is not done

- **Proved, given correct execution of this code:** distinctness of $\bar K_P$, and hence of $X_{\vec G}$, for all non-isomorphic tree posets and directed trees with $n\le17$. The certificate is exact modular arithmetic. No floating point or heuristics are involved.
- **Computed, not independently re-run:**
  - The $n=16,17$ runs were done once, on one machine.
  - CI reruns the full test suite and $n\le13$ from scratch on every push.
  - Anyone can rerun larger $n$ with the commands below.
- **Not done:** no proof for general $n$, and no progress on Conjecture 1.3 (labelled rooted trees).

## Reproduce

```sh
brew install nauty            # or: apt-get install nauty  (then link nauty-gentreeg as gentreeg)
make test                     # about 4 min
make verify-range N=15        # n = 2..15, under 1 min on 14 cores
tools/verify.sh 16            # about 2 min, about 12 GB of temporary data
tools/verify_k_bucketed.sh 17 14 4   # Kbar only, 4 passes; about 7 GB temporary data per pass
```

The seed defaults to `20261130`. Any seed works, because a different seed changes only the false-collision probability.
