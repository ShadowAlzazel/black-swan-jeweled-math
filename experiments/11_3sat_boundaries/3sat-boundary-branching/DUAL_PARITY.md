# Many parity equations can share a small dual boundary

The direct phase expansion of \(R\) supplied parity equations has \(2^R\) terms. Those terms can themselves form a factor graph with a small boundary. This experiment contracts them exactly when the graph of interactions between parity rows is a forest.

The 1,000-row control has 1,999 weighted input bits, affine rank 1,000 and kernel dimension 999. Its exact weighted count is computed through a path of 1,000 dual bits, using two-entry messages. An independent calculation on the original path agrees. The large kernel and large formal character sum coexist with a small exact contraction.

The method takes independent bit weights and an affine system \(Ax=b\). It includes the private-petal model, where a strict clause \(x_i\lor u_i\lor v_i\) gives weights \(w_i(0)=3,w_i(1)=4\) after the two private bits are summed out.

## The Fourier identity preserves dependent rows

Let \(a_i\) be column \(i\) of the supplied \(R\)-row matrix. The weighted number of solutions is

\[
N_b=\sum_{x:Ax=b}\prod_iw_i(x_i)
=2^{-R}\sum_{s\in\mathbb F_2^R}
(-1)^{b\cdot s}
\prod_i\left(w_i(0)+(-1)^{a_i\cdot s}w_i(1)\right).
\]

For each input assignment \(x\), the character sum
\(2^{-R}\sum_s(-1)^{s\cdot(Ax+b)}\) is one if \(Ax=b\), and zero otherwise. This proves the formula even when the supplied rows are dependent or empty. The normalization is \(2^R\), with \(R\) counting supplied equations. Row rank can be smaller.

This is a weighted affine-code version of Fourier duality for normal factor graphs. The displayed identity and its forest specialization are derived directly here. [Forney and Vontobel, Partition Functions of Normal Factor Graphs](https://arxiv.org/abs/1102.0316)

## Which dual factors are small?

The implementation requires every column \(a_i\) to touch at most two supplied rows. Write \(q_i=w_i(0)+w_i(1)\) and \(d_i=w_i(0)-w_i(1)\).

* A column touching no row contributes the scalar \(q_i\).
* A column touching one row contributes unary values \((q_i,d_i)\) on its dual bit.
* A column touching rows \(u,v\) contributes the binary table
  \[
  \begin{pmatrix}q_i&d_i\\d_i&q_i\end{pmatrix}.
  \]

The right side \(b_u\) contributes unary values \((1,(-1)^{b_u})\). Parallel columns between the same two rows multiply their binary tables entry by entry. The graph has one vertex per supplied equation and one edge per distinct pair of rows connected in this way.

When that graph is a forest, the signed sum contracts by the same two-state messages as in [PHASE_NOTES.md](PHASE_NOTES.md). Negative factor entries are allowed within this explicit Fourier calculation. The original bit weights remain nonnegative. Dividing the signed integer numerator by \(2^R\) yields a nonnegative integer exactly.

Graph recognition and factor construction take polynomial time. The contraction takes \(O(R+n)\) arithmetic operations after the factors are assembled, where \(n\) counts input bits. Integers have polynomial bit length in the encoded weights and system. The supplied implementation therefore has a polynomial bit-cost bound for this class, including recognition.

The code returns UNKNOWN if a column touches more than two rows or if the resulting row graph contains a cycle. These checks concern the supplied row representation. Choosing different linear combinations of equations could change the graph and would require its own search analysis.

## A witness is also available

For a positive count, set one input bit at a time. Temporarily zero its weight at value one and recompute the count. A positive result permits value zero. Otherwise choose value one. Nonnegative original weights ensure that one of the two choices preserves a positive count.

Conditioning changes weights while preserving the column supports and dual forest. At most \(n\) additional counts reconstruct a solution of the equations with positive original weight. This is polynomial. The code checks both the equations and the positivity of each selected local weight.

## A path with many coupled equations

Use private bits \(u_0,\ldots,u_{R-1}\), shared edge bits \(e_0,\ldots,e_{R-2}\), and equations

\[
u_j\oplus e_{j-1}\oplus e_j=b_j,\qquad
e_{-1}=e_{R-1}=0.
\]

Each private bit appears in one row, and each shared bit in two adjacent rows. There are \(2R-1\) input bits and \(R\) independent rows, leaving \(R-1\) free bits. Give every input bit weights \(3,4\). The dual graph is a path with table \(\left(\begin{smallmatrix}7&-1\\-1&7\end{smallmatrix}\right)\) on each edge.

As an independent check, the original edge bits also permit a two-state recurrence. Conditional on neighboring edge values \(l,r\), the private bit is \(b_j\oplus l\oplus r\). Multiply its weight and the next edge weight, then sum over \(r\). This positive recurrence agrees with the signed dual contraction at \(R=120\) and \(R=1,000\).

Removing all private bits makes the path incidence rows dependent. For all-zero \(b\), every edge bit is zero and the weighted count is \(3^{R-1}\). A right side with an odd total charge is inconsistent. Its signed numerator cancels exactly to zero. Both cases are checked at 120 and 1,000 supplied rows.

## Reproduce the evidence

Run `python3 -B run_dual.py --verify` to compare the deterministic calculations with [dual_results.json](dual_results.json). The implementation is [dual_parity.py](dual_parity.py). It imports the signed forest channel from [phase_tree.py](phase_tree.py).

All 512 binary \(3\times3\) matrices and all eight right sides are examined with weights \(3,4\). The structural test accepts 2,696 cases, comprising 1,645 SAT and 1,051 UNSAT outcomes. Every accepted count matches exhaustive assignment enumeration. The remaining 1,400 cases return UNKNOWN.

Another 180 random dual forests include parallel columns, empty equations, zero weights and unconstrained bits. Their 89 SAT and 91 UNSAT outcomes agree with exhaustive counts. SAT witnesses are reconstructed and checked. Separate controls verify repeated indices cancelling inside a row, parallel factor combination, the empty system and the two explicit unsupported graph types.

The existing single-parity phase replay continues to match its saved results. Many global parity rows become tractable here because the dual interactions have a small boundary. Arbitrary binary clauses added between input bits can destroy this factorization and require a new analysis.

## Transport from ordinary strict 3SAT

The [private-petal recognizer](petal_dual.py) accepts ordinary strict 3-CNF through `count_petal_forest(clauses)`. It compacts the occurring integer variable names, extracts the exact four-clause XOR blocks using the preceding `3sat-affine-boundary` module, and checks every remaining clause.

A recognized residual clause has exactly one variable from the affine core. Its other two variables appear in no core row and in no other residual clause. Private literal signs can be arbitrary. A positive core literal gives weights \((3,4)\), and a negative core literal gives \((4,3)\). Several petals on the same core bit multiply those weights. A core bit without petals has weights \((1,1)\). Duplicate copies of a clause impose the same predicate and are counted once.

These substitutions preserve the number of assignments of the whole original formula, because private leaves belonging to different petals are disjoint. The weighted core then enters the dual-forest counter. The returned count refers to the original occurring variables.

Every core solution extends to a recognized petal formula. Its private weights are strictly positive, so deciding SAT for this class already reduces to Gaussian elimination, regardless of the shape of the dual graph. The dual forest adds an exact counting guarantee. For general independent nonnegative weights, reject a bit whose two weights are zero and pin each bit with only one positive weight. Gaussian elimination decides feasibility of the remaining affine system. Shared binary couplings between visible bits fall outside this independent-weight model.

The API keeps decision and counting information explicit. For supported forests, `count_status` is EXACT and `count` is an integer. A consistent core with unsupported dual shape has `status` and `count_status` UNKNOWN, while `decision_status` is SAT and a checked witness is returned. A residual outside the private-petal pattern returns UNKNOWN. An inconsistent extracted core supplies an exact zero count and an XOR refutation.

Witness construction uses one Gaussian solution of the core. Set the visible bits to that solution. Whenever a core literal in a petal is false, set one of that petal's private literals true. Disjoint private leaves guarantee compatibility. The sparse assignment in original variable names is checked against every original clause.

The large strict-CNF control uses a path of \(R\) parity rows. Each interior row has one private core bit and its two adjacent shared edge bits. Each endpoint receives one extra core bit so its row also has three variables. Attach one positive private petal to every core bit.

| Supplied rows | Weighted core bits | Original strict variables | Strict clauses | Core kernel dimension |
|---:|---:|---:|---:|---:|
| 2 | 5 | 15 | 13 | 3 |
| 120 | 241 | 723 | 721 | 121 |
| 1,000 | 2,001 | 6,003 | 6,001 | 1,001 |

The 1,000-row case returns the exact 1,390-digit count and a checked original-CNF witness. Direct dual counting and an independent positive path recurrence agree. The latter integrates each endpoint's pair of private core bits to weights \((25,24)\), leaving interior weights \((3,4)\).

Run `python3 -B run_petal.py --verify` to reproduce [petal_results.json](petal_results.json). Full assignment enumeration checks 120 smaller recognized strict formulas, including arbitrary signs, repeated clauses and variable names near \(10^{20}\). Their outcomes are 102 SAT and 18 UNSAT. Additional controls cover an inconsistent parity core, a shared private leaf that must be rejected, an empty formula, and a cyclic dual graph with a SAT witness but an unsupported count. The 15-variable path is also checked by enumerating every original Boolean assignment.
