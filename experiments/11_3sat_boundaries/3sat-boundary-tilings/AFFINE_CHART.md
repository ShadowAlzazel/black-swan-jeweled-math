# Change the coordinates before measuring the boundary

Gaussian elimination can express a visible Boolean bit as a long XOR of latent bits. That expression depends on a choice of basis. In the 32-output test, one remaining clause reads 28 of the original kernel coordinates. Choosing coordinates from the visible parity expressions reduces every clause to a function of two coordinates. A flipped relation on the output cycle gives UNSAT by the same procedure.

Both 32-output controls are strict 3SAT with 560 variables, 464 extracted parity equations and 1,984 original clauses. The affine chart has rank 32. With a zero branching budget the two runs decide SAT and UNSAT, each with at most 64 binary clauses in its symbolic sweep. Every SAT witness is lifted and checked against the original clauses. These controls deliberately hide a binary formula inside invertible affine circuitry.

The [implementation](affine_chart.py) reuses parity extraction from the preceding `3sat-affine-boundary` experiment and the binary projection solver in this directory. It compacts the occurring variable identifiers before constructing any linear system. Declaring a large unused range therefore costs only its encoded length. SAT witnesses use a sparse map on the occurring variable names.

## Why the coordinate exchange is exact

Extract an affine core \(Ax=b\), and retain all other clauses as \(H\). When consistent, its solutions have the form

\[
x=x_0+Kt,\qquad t\in\mathbb F_2^k.
\]

For each variable \(x_v\) appearing in \(H\), let \(a_v\) be the row of \(K\) at \(v\). Then \(x_v=(x_0)_v+a_vt\). Choose a maximal independent subset of the nonzero \(a_v\), prioritizing variables by their number of residual occurrences and then their variable number. Gaussian elimination constructs this basis and expresses every other observable row in it.

Define \(y_j=a_{v_j}t\). Independence makes the map \(t\mapsto y\) surjective. Every Boolean choice of all the \(y_j\) therefore has a lift through the affine core, with

\[
x_{v_j}=(x_0)_{v_j}+y_j.
\]

All other observable variables become affine functions of \(y\). Core directions invisible to \(H\) can be discarded for decision. The selected original variable values give linear pins with which the code reconstructs a full witness.

## A testable polynomial promise

For each residual clause \(C\), let \(U_C\) be the union of the new coordinate supports of all its literals. Find a set \(B\) of at most \(b\) coordinates such that

\[
|U_C\setminus B|\le2\quad\text{for every }C.
\]

If a scope still has at least three unchosen coordinates, every successful \(B\) contains at least one of any three of them. Branching on those three options searches for \(B\) in \(O(3^b\operatorname{poly}(L))\). The implementation also rejects a branch if any scope needs more deletions than the remaining budget.

For each of at most \(2^b\) assignments to \(B\), every residual clause is a Boolean relation on at most two coordinates. Excluding each of its at most four falsifying assignments gives an equivalent binary, unit or empty clause. A binary sweep decides the conjunction. The total time has the form

\[
O\!\left((3^b+2^b)\operatorname{poly}(L)\right).
\]

Here \(L\) is the input bit length, including variable identifiers, and the polynomial includes chart construction and witness reconstruction. Taking \(b\le c\log_2L\), with fixed \(c\), gives a polynomial guarantee for the formulas passing this test. A failed budget returns UNKNOWN. The parameter measures the specific greedy chart and syntactic scopes. Another chart or a simplification of the clause functions could succeed after this implementation reaches its budget.

## Exact controls

The generator starts with a latent basis, mixes its rows using invertible row additions, and implements each resulting parity by strict three-bit XOR gadgets. It imposes a cycle of equalities on the visible outputs, padding the binary clauses with complementary private guards. Twisting one edge makes the cycle inconsistent.

| Visible outputs | Original variables | Maximum factor scope before coordinate exchange | Maximum scope afterwards | Budget | Outcomes |
|---|---:|---:|---:|---:|---|
| 12 | 106 | 12 | 2 | 0 | SAT and UNSAT |
| 32 | 560 | 28 | 2 | 0 | SAT and UNSAT |

The direct basis improvement is the factor scope reduction. Guard folding also removes residual variables before charting. The earlier joint counting solver returns UNKNOWN at its rank cap on these inputs and solves a stronger counting task.

Independent exhaustive truth tables check all 256 clause subsets on three variables and 180 seeded formulas on 3–9 variables, including 101 SAT and 79 UNSAT cases. At budget one, 81 of those 180 cases were decided. The remaining 99 returned UNKNOWN. A budget equal to the number of original variables decided every case correctly.

The selector reduction in [PROOFS.md](PROOFS.md) encodes an arbitrary original 3SAT formula as disjoint parity rows and binary implications. All 20 six-variable samples returned UNKNOWN at budget zero. At budget six the implementation agreed with exhaustive truth tables on all 15 SAT and five UNSAT inputs.

This method combines a computable affine change of coordinates with a strong backdoor to binary factors. Related algebraic SAT work uses XOR expressions inside disjunctive clauses and shows how general SAT reduces to clauses containing two such expressions. The source provides broader context and an established solver approach. [Andraschko, Danner and Kreuzer, SAT Solving Using XOR-OR-AND Normal Forms](https://doi.org/10.1007/s11786-024-00594-x)

Run `python3 -B run_affine_chart.py --verify` with the preceding sibling `3sat-affine-boundary` directory present. This regenerates [affine_chart_results.json](affine_chart_results.json) and compares it exactly with the saved results.
