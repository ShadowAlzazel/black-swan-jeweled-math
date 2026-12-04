# Let different parts of the jewel branch independently

A single global set of branching coordinates can be much larger than the number of choices along one dependency path. The adaptive solver uses a binary decision at a separator, then treats the independent pieces of each restricted formula separately. Independent pieces share the remaining depth budget. Their variable counts add.

On a connected strict 3SAT control with 1,533 variables, the residual ternary clauses require at least 256 variables in any ordinary global hitting set. The adaptive solver returned a checked SAT witness after at most five branch choices along any path. A 1,537-variable UNSAT companion required at most nine choices. The distinction between depth and total backdoor size is established in the literature. These controls instantiate it using our tiling and petal language. [Dreier, Ordyniak and Szeider, SAT Backdoors: Depth Beats Size](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2022.46)

## Exact procedure

The [solver](adaptive_boundary.py) imports normalization, complementary-triple folding and binary resolution from the preceding sibling directory `3sat-boundary-tilings`. It performs the following operations on each residual formula.

1. Fold exact complementary pairs and propagate all units. An empty clause proves UNSAT. A formula with no clauses supplies its implied assignments.
2. If every clause is binary or shorter, use the existing exact binary sweep and its witness reconstruction.
3. Otherwise split into components whose variable sets are disjoint. Solve every component using the same remaining depth. A single UNSAT component proves the conjunction UNSAT. All SAT components supply compatible witnesses.
4. For a connected residual, choose a variable whose deletion minimizes the largest connected component of the primal graph. Break ties by occurrence count and then variable name. Try both values, reducing the depth budget by one.

The separator scan tries every occurring variable and computes graph components in polynomial work. The primal graph joins every pair of variables appearing in a clause. Deleting a chosen variable gives a common supergraph for the remaining primal graphs under either assignment, so the graph criterion is valid for both branches. Clauses that become satisfied can split components further.

A successful branch proves SAT. Two UNSAT branches prove UNSAT. At the cap, an unresolved connected ternary formula returns UNKNOWN. An UNKNOWN branch still permits its sibling to prove SAT. An UNKNOWN component still permits another component to prove the conjunction UNSAT. Dedicated controls exercise both rules.

The public witness is a map using the original variable identifiers. The solver allocates only identifiers occurring in clauses. A test with labels near \(10^{22}\) allocates three variables. Tautologies, repeated literals, units and empty clauses are handled through the normal entry point.

## Why logarithmic depth is enough

Let \(d\) be the supplied branch-depth cap and \(L\) the serialized input length. At a disjunction node the two restrictions together have at most twice the parent formula's variable and clause mass. At a component split the masses add, because the components have disjoint variable sets and partition the clauses.

Consequently, at branch depth \(j\), the sum of residual masses is at most \(2^jL\), up to the repeated component-wrapper calls. Those wrappers contribute only a polynomial factor, since every nontrivial split strictly decreases the variable count in each child. For any fixed per-node polynomial exponent \(c\), the sum of node processing costs is bounded by \(O(2^d\operatorname{poly}(L))\). This includes the deterministic separator scan, simplification and binary leaves.

Taking \(d\le c_0\log_2L\), for fixed \(c_0\), gives a polynomial-time decision procedure on all inputs it finishes within that cap. Outside that class it may return UNKNOWN. The depth is measured for the deterministic choices made by this implementation. Searching over all separator choices would require a separate running-time analysis.

The established backdoor-depth theorem supplies fixed-parameter approximation algorithms for finding shallow trees into Horn and Krom formulas. Its parameter-dependent factor cannot automatically be treated as polynomial when the requested depth grows logarithmically with input size. Our explicit separator scan has its own polynomial cost and makes a narrower completion promise. [Dreier, Ordyniak and Szeider, 2024 journal version](https://repositum.tuwien.at/bitstream/20.500.12708/208047/1/Dreier-2024-Journal%20of%20Computer%20and%20System%20Sciences-am.pdf)

## A connected tree of NAE petals

Take a full binary tree of height \(h\), with one separator bit \(a_v\) at each tree vertex and \(\ell=2^h\) leaves. On every parent-child edge add \(a_u\lor a_v\). At a leaf \(a\), introduce private \(b,c\), and add

\[
(a\lor b\lor c)\land(\neg a\lor\neg b\lor\neg c).
\]

These two clauses impose NAE on the leaf triple. To make the input strict 3SAT, replace each binary edge clause \(D\) by

\[
(D\lor g)\land(D\lor\neg g)
\]

using a private guard \(g\). The fold recovers \(D\) exactly. The strict input has \(6\ell-3\) variables and \(6\ell-4\) clauses.

After folding, the \(\ell\) leaf triples have disjoint variable sets. Any ordinary variable set hitting every remaining ternary clause must therefore contain at least \(\ell\) variables. Choosing one variable per leaf attains that bound.

Branching on the root separates the two child subtrees under both values. At a leaf, assigning its separator makes both NAE clauses binary or satisfied. The displayed tree therefore certifies a branch depth of at most \(h+1\). The balanced separator scan chooses the root of a complete unassigned subtree, because its two sides have equal weight and any other vertex leaves a larger root-side component. Unit propagation can remove more than one tree level.

For an UNSAT companion, impose \(a=b\) and \(a=c\) at one leaf, using four padded binary clauses. The resulting leaf contradicts NAE for both values of \(a\). It adds four guards and eight strict clauses while preserving the same primal separation structure after folding. The inconsistency must be established through the normal solver path.

| Height \(h\) | Leaves | Strict variables, SAT control | Static hitting lower bound | Observed SAT depth | Observed UNSAT depth |
|---|---:|---:|---:|---:|---:|
| 0 | 1 | 3 | 1 | 1 | 1 |
| 2 | 4 | 21 | 4 | 2 | 3 |
| 4 | 16 | 93 | 16 | 3 | 5 |
| 6 | 64 | 381 | 64 | 4 | 7 |
| 8 | 256 | 1,533 | 256 | 5 | 9 |

The numbers are measured for the implementation's fixed ordering and simplification rules. The certified upper bound is \(h+1\) on both controls.

The normalized SAT family also has an independent counting recurrence. Let \(U_h,V_h\) count assignments with the root zero and one, before multiplying by the free guard choices. A leaf has \(U_0=V_0=3\). A zero root forces its children to one, while a one root leaves both children free. Hence

\[
U_h=V_{h-1}^2,\qquad
V_h=(U_{h-1}+V_{h-1})^2.
\]

Exhaustive truth tables on normalized instances of 3, 7 and 15 variables give totals \(6,45,3321\), matching the recurrence. The adaptive implementation decides feasibility and reconstructs witnesses.

## Reproduce and assess the remaining question

Run `python3 -B run_adaptive.py --verify` to rebuild [adaptive_results.json](adaptive_results.json). Python's standard library and the preceding sibling tilings directory suffice.

The saved audit includes all 256 clause subsets on one triple, 150 seeded formulas on 3–9 variables with 1,058 comparisons across depth caps, the ten tree controls, independent counting controls, sparse labels and five edge cases. Every completed decision matches its truth-table or constructive control. At depth one, the random formulas yielded 76 SAT, ten UNSAT and 64 UNKNOWN outcomes.

These results support measuring the depth of interacting regions as well as the size of one global coordinate cut. Dense constraints can prevent separators from splitting the formula, and neither the balanced scan nor the known backdoor results establish logarithmic depth for unrestricted 3SAT.
