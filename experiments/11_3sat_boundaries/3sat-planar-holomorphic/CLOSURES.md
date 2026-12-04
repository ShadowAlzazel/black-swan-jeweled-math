# Several cycle checks from unions of implication closures

The earlier edge-difference solver sent a binary formula with one independent cycle equation to the one-XOR routine. This experiment extends that decision method to any fixed number of independent parity equations. Its first transported control is the Fano plane. The previous solver returned UNKNOWN. The binary relaxation is SAT, but imposing all eight independent cycle equations makes it UNSAT.

## Why rank bounds the number of closures

Write the binary clauses as \(H(x)\) and the parity equations as \(Ax=b\) over \(\mathbb F_2\). Gaussian elimination either proves an affine contradiction or reduces to \(r=\operatorname{rank}A\) independent rows. Find a binary model \(a\) using the preceding binary sweep. If \(Aa=b\), this model already solves the problem. Otherwise let \(y=x\oplus a\), so the target for \(y\) is \(b+Aa\).

The all-zero assignment satisfies the shifted binary clauses. After normalization, each such clause is an implication, a negative unit, or a negative pair forbidding both endpoints to be one. A set \(S=\{i:y_i=1\}\) is feasible when it is closed under implications and avoids those forbidden sets.

Suppose some feasible \(S\) reaches the target syndrome. Choose an inclusion-minimal such \(S\), and collapse strongly connected components of its implication graph to form a directed acyclic graph. Closure of \(S\) ensures that each component is also an entire component of the original graph. A source component in the induced graph has no incoming implication from another component of \(S\). Deleting any collection of source components leaves a closed subset, and taking a subset preserves negative units and pairs.

Each source component \(C\) contributes the syndrome vector \(A{\bf1}_C\). A nonempty group of sources with zero XOR could be deleted while preserving the target, contradicting minimality. Their syndrome vectors are therefore linearly independent, so there are at most \(r\) sources. Every component of \(S\) is reachable from a source. Consequently some solution is a union of at most \(r\) sets obtained by taking a vertex and all vertices it implies.

The implementation computes distinct feasible reachability sets, then enumerates unions of up to \(r\). Every union is checked again for exclusions, since two sets feasible in isolation may conflict together. Syndrome checks apply to the union itself, so a vertex common to multiple closures contributes once. Returned witnesses are checked against the original binary clauses and all supplied parity rows. [One-parity background in Stroeks and Terhal, Appendix C](https://arxiv.org/html/2412.06383v2#A3)

For \(n\) occurring variables, there are at most \(n\) distinct reachability sets. The exhaustive part checks at most \(\sum_{j=1}^{\min(r,n)}\binom{n}{j}\) candidates, with polynomial work per candidate and polynomial preprocessing. Thus the guarantee is polynomial for fixed \(r\), with the exponent growing with \(r\). The routine defaults to rank eight and 500,000 candidate families. It can return UNKNOWN at either cap. Exact contradictions and an already suitable base model can settle cases before either cap matters. The proof does not bound the transported rank for general 3SAT.

## Controls

The overlap test uses \(x\Rightarrow z\), \(y\Rightarrow z\), and the two equations \(x\oplus z=0,\ y=1\). The unique model is \(111\). It needs both the closure of \(x\) and the closure of \(y\). These sets overlap at \(z\), so XORing the two sets would remove a required bit.

The Fano transport produces 14 edge variables, seven binary clauses, and eight independent cycle equations. The solver rules out the binary base model and then exhausts 12,910 nonempty closure families. It returns UNSAT, matching all 128 assignments checked directly on the seven source bits. A rank cap of seven returns UNKNOWN.

| Independent check | Outcome |
|---|---|
| All target syndromes across 200 seeded binary formulas | 1,452 decisions agree with full truth tables, including 327 SAT and 1,125 UNSAT |
| Overlap control | Rank two, exactly two closures in the returned witness |
| Repeated and dependent rows | Cancellation and rank reduction agree with the original rows |
| Contradictory rows | Returned source-row indices XOR to \(0=1\) |
| Sparse identifiers | The largest identifier is \(10^{30}\), and only three occurring labels are allocated |
| Search cap | A zero candidate cap leaves the overlap control UNKNOWN |

A compact limit on any extension based only on parity rank comes from clique selection. For each color class of a graph, NAND clauses allow at most one selected vertex. One odd parity row per class requires one selected vertex. NAND clauses between incompatible vertices in different classes enforce adjacency. Satisfiability then asks for a clique with one vertex per color. This construction has parity rank equal to the number of nonempty color classes. It explains why an improved dependence on \(r\) would have consequences beyond tiling loops.

## Reproduce

Run `python3 -B run_closure.py --verify` from this directory. It checks the saved [closure results](closure_results.json). The solver imports the previous `3sat-boundary-tilings` binary sweep. The Fano replay additionally uses the `3sat-boundary-branching` transport. Both are sibling directories under `results`.
