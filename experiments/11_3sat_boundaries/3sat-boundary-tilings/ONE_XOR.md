# One global parity equation can cross a large binary boundary

The conjunction of an arbitrary 2-CNF \(H\) and one equation
\[
\bigoplus_{v\in S}x_v=b
\]
has a polynomial decision algorithm with a reconstructible witness. Neither the size of \(S\) nor the grid boundary needs to be small. Classical 2-SAT with fixed Hamming weight parity is proved in Theorem C.1 of Stroeks and Terhal. The implementation here gives the boundary calculation directly for an arbitrary support \(S\). To obtain arbitrary support from their total-parity formulation, add a copy \(x'_v=x_v\), encoded by two binary clauses, for each variable outside \(S\). Each such pair cancels in the total parity. [Complexity of Fermionic 2-SAT, Quantum 9, 1900 (2025), Appendix C](https://arxiv.org/abs/2412.06383)

## A reachable set carries the required change

First find a model \(a\) of \(H\). If its support parity is \(b\), it is already a witness. Otherwise change coordinates by \(y_v=x_v\oplus a_v\). The all-zero vector now satisfies the binary clauses. Every surviving clause is one of

* An implication \(y_u\Rightarrow y_v\).
* An exclusion \(\neg y_u\lor\neg y_v\).
* A negative unit \(\neg y_u\).

A satisfying set \(Y=\{v:y_v=1\}\) is closed under the implications and contains neither a forbidden pair nor a forbidden singleton. Flipping the required parity asks for such a \(Y\) with \(|Y\cap S|\) odd.

For each variable \(v\), compute its reachable set \(R(v)\) in the implication graph. Test the exclusions and \(|R(v)\cap S|\). Any feasible set with odd overlap gives a witness by flipping those coordinates of \(a\).

Why must one of these at most \(n\) trials work whenever a witness exists? Contract the implication graph into strongly connected components. A closed set is a union of components and includes every successor of its chosen components. Give each component weight equal to its overlap with \(S\), modulo two. If a closed satisfying set has odd weight, it contains an odd component with no proper odd descendant. Its reachable set has odd weight and is contained in the original satisfying set. Containment preserves all exclusions. Every variable in that component therefore generates a valid trial.

The code first compacts every variable identifier occurring in the clauses or support. Here \(n\) counts these distinct occurring identifiers, and \(m\) counts the binary clauses. The declared upper bound on identifiers can be \(10^{20}\) while the algorithm allocates two variables. The returned witness contains the occurring original identifiers and leaves unmentioned variables free.

The code uses the existing binary resolution sweep to find \(a\). Its clause universe is \(O(n^2)\), and its candidate resolution work is \(O(n^3)\). The added reachability step costs \(O(n(n+m))\), using elementary adjacency lists. Input reading, compacting labels, output and integer indices have polynomial bit cost in the serialized input length. A linear-time 2-SAT subroutine would reduce the base step. The supplied implementation has the stated polynomial bound on every supported input, including sparse large identifiers.

## Exact checks

Run `python3 -B run_one_xor.py` to generate `one_xor_results.json`, then use `--verify` for deterministic replay. Python's standard library suffices.

| Control | Exact outcome |
|---|---|
| All 256 subsets of eight signed binary clauses on a three-vertex path, every support and both right sides | 4,096 decisions checked against all eight assignments. |
| Seeded random formulas on 3–9 variables | 120 SAT and 120 UNSAT decisions checked independently by truth tables. |
| Empty supports, free variables, contradictory units, repeated support entries and declared bounds of \(10^{20}\) | All eleven edge cases pass. Repeated parity variables cancel, and sparse witness identifiers are checked. |
| \(24\times24\) grid with one signed duplicate per vertex | 1,152 variables and 2,256 binary clauses. Both total-parity answers are decided with at most 1,152 reachable-set trials. The parity core has residual projection rank 1,151. |

The wide control uses \(x_u\lor x_v\) on the original grid edges and \(y_v=x_v\oplus s_v\) on each signed duplicate. The global parity of all original and duplicate bits equals \(\bigoplus_v s_v\). There are at least \(2^{288}\) binary models on the \(24\times24\) case, obtained by choosing one grid color freely while fixing the other color to one. The matching parity returns a checked witness. The opposite parity returns UNSAT after testing the implication closures. The binary sweep's peak is 2,256 clauses. A support containing just one original grid vertex also admits both parity values, exercising the coordinate-changing step.

## Why exchanging summaries needs care

With two parity targets, taking a linear span of feasible closure syndromes can already invent a witness. The clause \(\neg x\lor y\) allows the implication closures \(\{y\}\) and \(\{x,y\}\). Their vectors are \((0,1)\) and \((1,1)\). Their linear span contains \((1,0)\), which violates the clause. The replay checks this example. The one-equation proof uses the existence of a single parity-changing closure and does not require a span calculation.

There is a compact exact obstruction to a proposed loop that sends affine information from the binary part to the parity part and binary information in the reverse direction.

Take all eight signed 3-clauses on variables \(x_1,x_2,x_3\). Their conjunction has zero models. For each clause \((a\lor b\lor c)\), introduce private selectors \(p,q,r\), impose \(p\oplus q\oplus r=1\), and add \(p\Rightarrow a,\ q\Rightarrow b,\ r\Rightarrow c\). This gives 27 variables, eight disjoint parity triples and 24 binary implications. The earlier selector proof establishes that the conjunction is UNSAT.

The parity part projects onto every pair of variables as all four assignments. To extend a prescribed pair, fill any remaining bit in each triple to make its parity odd. Hence the parity part entails no nontrivial unit or binary clause.

The affine hull of the binary part's models is the entire 27-dimensional cube over \(\mathbb F_2\). All selectors set to zero allow the three original variables to vary freely. For each selector, choose original values making its selected literal true. Turning just that selector on preserves the binary clauses. Differences of these model pairs provide every coordinate direction. Thus the binary part entails no nontrivial affine equation.

Even exchanging every consequence of those two types reaches a fixed point immediately on this unsatisfiable instance. The experiment checks 1,404 pair assignments for the parity part and explicit model differences spanning all 27 binary coordinates. This obstruction concerns the specified exchange rule. The one-equation algorithm succeeds by asking a global reachability question, and multiple independent parity equations require additional structure or a more expressive calculation.

The files `one_xor_2sat.py` and `run_one_xor.py` implement the positive result and controls. The general mixture of binary clauses and disjoint ternary parity rows already contains every strict 3SAT instance by the selector construction. A uniform polynomial procedure for that mixture would settle \(P=NP\).
