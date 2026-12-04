# Put every strict 3SAT instance into the loop-consistency experiment

The difference transformation has a direct connection to the unrestricted decision problem. Every strict 3SAT formula can be transformed, with linear growth in the number of clauses, into complementary signed NAE factors. Their edge-difference representation consists of binary clauses together with cycle-consistency equations.

For each source clause \((a\lor b\lor c)\), introduce a private selector \(s\) and a shared anchor \(t\), and impose

\[
\operatorname{NAE}(a,b,s)\land\operatorname{NAE}(\neg s,c,t).
\]

Each NAE factor becomes its two complementary strict clauses. A source with \(n\) occurring variables and \(m\) distinct clauses therefore gives \(n+m+1\) variables and \(4m\) strict clauses. The implementation removes duplicate source clauses and compacts the variable names. It preserves the original names for witness reconstruction.

## Why the source answer survives

If \(t=0\), the second factor imposes \(\neg s\lor c\). When \(a=b=0\), the first factor forces \(s=1\), which forces \(c=1\). When \(a=b=1\), the first forces \(s=0\), which satisfies the second. When \(a\ne b\), taking \(s=0\) also satisfies both. Existence of \(s\) is therefore equivalent to \(a\lor b\lor c\).

The anchor is shared by every gadget. Complementing every Boolean variable preserves each signed NAE relation, because every literal value is complemented. Any encoded model can therefore be normalized to \(t=0\). More directly, the source value of original variable \(x_i\) is its encoded value XOR \(t\). This also transports negated literals correctly.

The [implementation](nae_reduction.py) constructs both the clauses and witness maps. A satisfying source assignment extends with either anchor orientation. An encoded witness lifts to a satisfying source assignment. The number of selector extensions depends on the source assignment, so the construction is used for decision.

## Every local pair choice leaves many cycles on dense sources

For each NAE triple, choose any two of its three graph edges that connect its vertices. This covers all three local spanning-pair choices, rather than one ordering convention. The resulting edge labels must have XOR zero around every graph cycle to lift back to vertex bits.

Consider one selector \(s\). Its first triple connects it to \(a,b\), so at least one chosen edge joins \(s\) to that set. Its second triple connects it to \(c,t\), so at least one chosen edge joins \(s\) to that set. The sets of endpoints are disjoint because the source clause has three distinct variables and \(t\) is fresh.

Thus every selector has at least two incident edges. No edge joins two private selectors. There are at least \(2m\) distinct edges in the chosen graph. Every gadget connects to the shared anchor and all source variables occur, so the graph is connected. Its cycle rank is consequently

\[
\mu=|E|-|V|+1
   \ge 2m-(n+m+1)+1
   =m-n.
\]

The lower bound holds for every combination of local pair choices in this encoding. When \(m=4n\), it gives at least \(3n\) independent cycle equations. Optimizing those local choices alone cannot always make the graph unicyclic. The bound concerns this representation and permits later transformations, combinations of equations and alternative factorizations.

Many cycle equations can still be easy when their interaction graph has a useful structure. The [dual parity experiment](DUAL_PARITY.md) handles such a class exactly. The open question is how to control the combined interaction cost for every source formula.

## Exact checks

Run `python3 -B run_reduction.py --verify` to regenerate [reduction_results.json](reduction_results.json).

* All eight signed source clauses, all eight source assignments and both anchor orientations give 128 local checks. Every accepted extension lifts correctly.
* Exhaustive enumeration of 19,296 encoded assignments across 60 small formulas recovers exactly the satisfying source assignments.
* The eight-clause contradiction on three variables gives a 12-variable, 32-clause encoded contradiction. Every encoded assignment is checked.
* Every local pair choice is examined on source sizes one through four, up to 6,561 skeletons for the largest case.
* Larger sources on 6, 12 and 24 variables with four times as many distinct clauses are checked with 120 sampled skeletons each. Their rigorous all-choice cycle lower bounds are 18, 36 and 72. Sampling supplements the proof.
* A source using names near \(10^{25}\) compacts to five encoded variables.
