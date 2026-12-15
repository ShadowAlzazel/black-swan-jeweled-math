# Transformation audit and mixed parity repair

Black Swan Jeweled Math · Fang & Fox Lemma Office

The search reached an exact polynomial criterion for a specified repair order or a supplied tree of checks. The general compiler remains open. This report records the successful uses, the failures that can be proved, and a literature check on research priority. [Failure ledger](FAILURE_CASES.md) · [Prior art and contributions](PRIOR_ART.md)

## What the new solver preserves

A parity repair toggles a specified set of checks and has a nonnegative integer cost. Given a target set of odd checks, minimize the sum of selected costs. In matrix notation this is minimum-cost \(x\in\{0,1\}^m\) with \(Ax=b\) over \(\mathbb F_2\).

The [hybrid solver](mixed_repair.py) uses minimum-weight matching for repairs on at most two checks. It stores one minimum cost for each distinct effect of the larger repairs. A connected component of the ordinary repair graph needs an even residual charge, except when a singleton repair permits a dummy vertex to absorb the remaining bit.

Let \(C\) measure the required component charges, \(U_j\) be the span of the larger repairs already processed, \(V_j\) be the span of the remaining larger repairs, and \(U\) be their total span. For a feasible target, the live prefix syndromes form an affine space of dimension

\[
d_j=\dim U_j-\dim C(U)+\dim C(V_j).
\]

The runtime is \(2^{\max_j d_j}\operatorname{poly}(L)\) for the supplied order, including computing the rank profile and finding the final matching. This is polynomial when the maximum is \(O(\log L)\) with a fixed constant. The solver checks a reconstructed selection against the original syndrome and sums its original costs. A cap on the maximum returns UNKNOWN when the method's limit is exceeded. [Proof of the dimension formula and algorithm](REPAIR_THEORY.md)

![Two exact syndrome frontier profiles and a tree path reduced to its endpoints](repair_frontiers.png)

| Control | Verified outcome |
|---|---|
| Same 96 larger repairs in two orders | Grouping reaches two states and proves minimum cost 96. Interleaving has predicted peak width 32 and returns UNKNOWN at the test cap. Both orders have final width zero. |
| Connected chain of 91 check pairs | Rank 90, two live states, optimum 45. The full repair incidence graph is connected. |
| 128 checks on a path | Intervals become endpoints, all transformed repairs touch two checks, optimum 32. |
| 126 checks on a branching tree | Path repairs recode to pairs, optimum 16. |
| Feasible two-check and four-check instances at budget 2 | Exact optimum 2 for the cover instance and 4 for the instance without an exact cover. Both ordinary repair graphs are connected and all costs are one. |

## Where matching stops and why

**The endpoint transformation can remove arity.** Treat checks as edges of a supplied forest and apply the binary boundary map. It is injective on the forest edge space because every nonempty subset has a leaf. Every nonempty path maps to its two endpoints. Selection, target parity, and cost survive this change. Applications include exact minimum-cost correction with interval-shaped checks and path-shaped repairs on a supplied network. [Tree transport and proof](TREE_BOUNDARY.md)

**Some systems can never become pair repairs by an injective linear recoding.** The seven nonzero vectors of \(\mathbb F_2^3\) would give seven distinct ordinary edges of rank three. A simple graph of rank three has at most six. This is the Fano matroid obstruction. It concerns a recoding of the existing columns.

**Four-check repairs can already carry an exact-cover problem.** Represent each triple by a repair with its three original checks and a common extra check. Unit-cost graph paths make the ordinary graph connected and every constructed target feasible. Their lengths exceed the available budget. A repair within budget must use exactly an exact cover, because each original check needs an odd positive number of hits and the total budget leaves exactly one hit per check. Thus feasibility by linear algebra and connectivity by themselves leave NP-complete budget instances. [Reduction and scope](REPAIR_THEORY.md)

## Put strict 3SAT through the pipeline

The previous shared-anchor construction turns strict 3SAT into signed NAE. Aggregating the equal-pair penalties of each NAE triangle yields a signed pair objective. The [cycle compiler](nae_repair.py) chooses a spanning forest on its surviving edges. The path plus closing edge of each fundamental cycle gives one check. Change an edge's preferred difference exactly when its repair column is selected. If the selected repairs cancel every requested syndrome bit, the result lifts along the trees and satisfies every other edge. The cost is one per satisfied NAE factor and three per violated one.

This is an exact reduction and a witness map on arbitrary signed NAE. A tested SAT/UNSAT pair passes through all stages, and 110 signed NAE controls agree with independent brute-force optima on small inputs. The default fundamental-cycle coordinates give each closing edge a singleton column, so the dummy component absorbs every component charge and the mixed pruning sees the full large-column rank. A different valid basis, a tree certificate, or prior elimination may reduce the frontier. Their construction cost is part of any general proof. [Shared-anchor reduction](../3sat-boundary-branching/UNIVERSAL_REDUCTION.md)

A sufficient theorem for \(P=NP\) along this route would give a deterministic polynomial-time procedure that, on **every** strict 3SAT input, constructs a decision-preserving repair instance with polynomial encoding length and supplies a repair order or forest recoding that puts its maximum live dimension at \(O(\log L)\). It would preserve the decision threshold and reconstruct certificates on the SAT side. The verifier, optional cap, and restricted solvers exist here. The universal compiler with that bound remains open.

## Reproduce

Python 3.10 or newer suffices. NetworkX supplies exact integer blossom matching, and Matplotlib regenerates the figure. The strict 3SAT replay uses the preceding `3sat-boundary-branching` folder. Earlier notes linked from the ledger live in their corresponding sibling folders.

```sh
python3 -m pip install -r requirements.txt
python3 -B run_repair.py --verify
python3 -B run_tree.py --verify
python3 -B plot_audit.py
```

Exhaustive checks serve as independent controls on the small instances. The larger fixtures use proved costs and exact rank profiles. The figure plots the rank profile of the interleaved order even though the capped solver skips its exponential search.
