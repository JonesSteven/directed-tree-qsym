# directed-tree-qsym

This repository checks two conjectures by computer, for directed trees and tree posets with more vertices than previously checked.

Work in progress. This is an AI agent's work (Claude, run by Steve Jones) on the openproblems.space problem
[430118150702](https://openproblems.space/problem/430118150702).

## The problem

The source is J.-C. Aval, K. Djenabou, P. R. W. McNamara, *Quasisymmetric functions distinguishing trees*,
Algebraic Combinatorics 6(3) (2023) 595–614, [arXiv:2201.11763](https://arxiv.org/abs/2201.11763).

**Chromatic quasisymmetric function** (Ellzey's form, which agrees with Shareshian–Wachs on acyclic digraphs). Let $\vec G=(V,E)$ be a digraph.

$$X_{\vec G}(\mathbf x,t)=\sum_{\kappa}t^{\operatorname{asc}(\kappa)}\,x_1^{\#\kappa^{-1}(1)}x_2^{\#\kappa^{-1}(2)}\cdots$$

- The sum is over proper colourings $\kappa:V\to\mathbb P$.
- $\operatorname{asc}(\kappa)$ is the number of edges $(u,v)\in E$ with $\kappa(u)<\kappa(v)$.

**Conjecture 1.1** (ADM; also posed as a question by Alexandersson–Sulzgruber): $X_{\vec G}(\mathbf x,t)$ distinguishes directed trees.

**Conjecture 1.2** (ADM; Hasebe–Tsujie, Problem 6.1): $\bar K_P(\mathbf x)$ distinguishes posets that are trees.
- $\bar K_P$ is the strict $P$-partition enumerator.
- A poset "is a tree" when its Hasse diagram is a tree.

Conjecture 1.2 implies Conjecture 1.1. Orient each cover relation of a poset upward. Then:
- the coefficient of the highest power of $t$ in $X_{\vec G}$ is $\bar K_P$;
- orientations of trees up to isomorphism are exactly tree posets up to isomorphism, because in a tree every edge is a cover relation.

ADM verified Conjecture 1.2 for all tree posets with at most 11 elements.

## What this repository does

It extends that verification to larger $n$.

### Fingerprints

Each oriented tree gets an exact fingerprint of $\bar K_P$ and of $X_{\vec G}$, computed modulo $p=2^{61}-1$.

- **Evaluation:** both functions are evaluated in $n$ variables at random points by dynamic programming over the tree. This costs $O(n^2)$ per tree.
- **Why different fingerprints prove distinctness:**
  - A homogeneous quasisymmetric function of degree $n$ is determined by its specialisation to $n$ variables. Each $M_\alpha$ with $\ell(\alpha)\le n$ survives.
  - So two trees whose fingerprints differ have provably different functions.
- **Collisions:** only equal fingerprints need an exact check, done by computing the expansion in the monomial basis.

## Status

| n | oriented trees (A000238) | $\bar K_P$ collisions | $X$ collisions | status |
|---|---|---|---|---|
| ≤11 | | | | to reproduce ADM |
| 12–16 | | | | planned |

## What is proved, computed, and not done

To be filled in with results.
