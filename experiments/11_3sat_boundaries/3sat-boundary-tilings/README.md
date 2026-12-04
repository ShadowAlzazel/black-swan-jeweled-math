# How much must a 3SAT tile remember?

Black Swan Jeweled Math · Fang & Fox Lemma Office

A square grid gives two exact answers to the boundary question. A straight cut through 40 rows has **267,914,296 different ways a valid past can constrain the future**. The same strict 3SAT input can be decided with a peak of **3,120 binary clauses** by asking which futures have at least one completion. Both numbers refer to the same 6,240-clause input. Changing the question carried by the boundary changes the cost.

![A grid cut with three forced bits and the growth of exact seam patterns versus binary clauses](boundary_growth.png)

## The worst case for explicit states

Put a bit at every grid vertex. Every edge requires at least one endpoint to be one. Encode each edge as two strict three-literal clauses using a fresh variable with opposite signs. A past zero forces the facing future bit to one. The zeros along one column can occupy any nonconsecutive set of rows. Each such set permits a different collection of completions. A straight cut of height \(h\) therefore has exactly \(F_{h+2}\) live continuation types, where \(F_0=0,F_1=1\). This is where the golden ratio enters the tiling.

The full Boolean relation across the straight seam also has matrix rank \(F_{h+2}\), even over the complex numbers. Separate invertible changes of basis on the two sides preserve this rank. An arbitrary sweep order on an \(h\times h\) grid with \(h\ge2\) has some cut requiring at least \(2^{h/96}\) types. The same argument applies to a fixed binary tree of variable partitions when a cut must transmit the whole relation through one label or one linear index. Bounded-degree expanders strengthen the growth to \(2^{\Omega(n)}\) for \(n\) graph vertices. The [proofs](PROOFS.md) give the constants, model and guard-variable treatment. Exponential ordered-decision-diagram bounds for graph CNFs are established in the literature. [Bova and Slivovsky, Theorem 19](https://doi.org/10.1007/s00224-016-9715-z)

| Grid | Smallest possible peak of live types over every vertex order | Subsets examined |
|---|---:|---:|
| \(2\times2\) | 2 | 16 |
| \(2\times4\) | 3 | 256 |
| \(3\times3\) | 5 | 512 |
| \(3\times5\) | 5 | 32,768 |
| \(4\times4\) | 8 | 65,536 |

The optimum table uses subset dynamic programming. It excludes the dead continuation and includes every variable permutation implicitly. On the \(2\times2\) square, choosing a better order actually beats the straight seam's three types.

## A polynomial decision transformation

Fold complementary triples \((D\lor g)\land(D\lor\neg g)\) into \(D\). In a binary residual, eliminate a past bit by resolution. The new clauses express exactly which future assignments can still be completed. With \(q\) surviving variables there are at most \(2q^2+1\) distinct clauses of width at most two. This bound holds in **every** elimination order. The implementation reconstructs a SAT witness and checks it against the original clauses. For an unsatisfiable binary residual, elimination produces the empty clause. [Eén and Biere on variable elimination](https://cca.informatik.uni-freiburg.de/papers/EenBiere-SAT05.pdf)

The transformation also handles genuine ternary clauses. After folding, choose up to \(b\) variables meeting every remaining triple. Trying each variable of an uncovered triple finds such a set, if one exists, in \(3^b\operatorname{poly}(L)\) work. Its at most \(2^b\) assignments each yield a binary residual. This gives a polynomial guarantee whenever \(b\le c\log_2 L\) for fixed \(c\), including the cost of finding the variables. Here \(L\) is input bit length. A budget miss returns **UNKNOWN**. The algorithm implements a strong backdoor into 2-CNF and answers the decision question. [Pfandler, Rümmele and Szeider on detection and evaluation](https://ijcai.org/proceedings/2013/159)

| Exact control | Outcome |
|---|---|
| \(40\times40\) positive grid | SAT, 3,120 binary clauses at peak. All vertices set to one already witness satisfiability. |
| \(12\times12\) signed grid of equality constraints | SAT, peak 596 binary clauses. |
| Same grid with one equality changed to inequality on a cycle | UNSAT, peak 614 binary clauses. |
| Earlier even and odd tetrahedra | The solver found the same two branching variables for both. The even case returned SAT. The odd case exhausted four branches and returned UNSAT. |
| 160 seeded random eight-variable formulas with 34 strict clauses each | A budget of four decided 159, with one UNKNOWN. At budget eight all 134 SAT and 26 UNSAT answers matched exhaustive truth tables. |
| Earlier 120-bit chain forbidding 000 and 111 | This representation needs 40 branching variables. Its width-two sweep from the earlier experiment still uses at most four states. |

## Where the next transformation has to work

One parity equation can be compact precisely where clause projection grows exponentially. Our strict XOR chain with 11 visible bits starts with 36 ternary clauses. Eliminating its eight internal bits gives **1,024** ordinary clauses on the visible bits. The minimum for \(m\) visible bits is exactly \(2^{m-1}\). A single affine equation describes the same future assignments.

There is also an exact test for any proposed combination of parity and binary clauses. For each original clause \((a\lor b\lor c)\), make three private selectors \(p,q,r\). Require odd parity and add \(p\Rightarrow a,\ q\Rightarrow b,\ r\Rightarrow c\). At least one selector must point to a true literal. Conversely any true literal supplies a valid choice. The parity triples of different clauses are disjoint, and the binary constraints alone form stars. Their interaction can still express every strict 3SAT formula with linear growth in the number of literals. A polynomial worst-case procedure for these mixed instances would settle \(P=NP\). Current evidence gives a restricted polynomial procedure, exact obstructions, and a target for testing future summaries. [Cook's problem statement](https://www.claymath.org/wp-content/uploads/2022/06/pvsnp.pdf)

## Further transformations in this experiment

Choosing a boundary representation and choosing its coordinates are separate steps. The [affine chart experiment](AFFINE_CHART.md) extracts a parity core, chooses independent visible parity expressions as coordinates, and looks for a small set of coordinates whose assignment leaves only two-bit factors. On strict 3SAT controls with 560 variables, this turns maximum factor scope 28 into scope two and decides both SAT and UNSAT with zero branching. Its polynomial guarantee includes the search for a coordinate cut of logarithmic size, in the specific deterministic chart.

The [one global parity experiment](ONE_XOR.md) handles arbitrary binary clauses together with one arbitrary-support XOR equation in polynomial time, with no boundary-width restriction. It tests reachable sets after translating a binary model to zero. A 1,152-variable signed grid has at least \(2^{288}\) binary models. Both global-parity outcomes are decided. The same note gives an unsatisfiable 27-variable instance where exchanging every binary consequence of the parity part and every affine consequence of the binary part immediately stalls. Classical fixed-parity 2-SAT has an established polynomial algorithm. [Stroeks and Terhal, Appendix C](https://arxiv.org/abs/2412.06383)

The [petal symmetry experiment](ORBIT_BOUNDARY.md) has three exact continuation rows, then five after one local clause, then \(2^m\) when every position receives its own petal. Independent petals still permit the exact aggregate \(2\cdot7^m-3^m\). Fixing the output parity to \(p\) gives \(7^m+(-1)^{p+m}-[p=0]3^m\). Euler's identity supplies the two exact parity channels through \((-1)^x=e^{i\pi x}\). Each formula and its conditions are explicit.

These are restricted polynomial procedures and obstructions for specified summaries. The missing general result is a polynomial-cost way to control the nonlinear interactions after transformation on every input.

## Reproduce

From this directory, run `python3 -B run_experiments.py --verify` with Python 3.10 or newer. The numerical checks use only the standard library. Run `python3 -B plot_results.py` with Matplotlib to regenerate the figure. The experiment can be extracted at the Fang & Fox repository root as one new directory.

For the extensions, run `python3 -B orbit_boundary.py --verify`, `python3 -B run_one_xor.py --verify` and `python3 -B run_affine_chart.py --verify`. The affine chart imports the preceding sibling `3sat-affine-boundary` directory. The other numerical experiments are self-contained within this new directory. `NEW_FILES.json` records SHA-256 hashes of the delivered additions other than the manifest itself.

* [Exact outputs and witness-check results](results.json)
* [Boundary and reduction proofs](PROOFS.md)
* [Symbolic solver and selector transformation](symbolic_boundary.py)
* [All-order optimizer and matrix-rank audit](grid_boundaries.py)
* [Generators, truth checks and deterministic replay](run_experiments.py)
