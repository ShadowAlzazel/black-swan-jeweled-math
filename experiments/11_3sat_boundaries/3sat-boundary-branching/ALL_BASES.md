# Merge the factors before choosing the coordinates

The earlier chart method looked for a small set of affine coordinates to fix until each original clause became a two-bit factor. A rank certificate shows that this parameter can stay linear under every invertible Boolean affine change of coordinates. Complementary clauses then supply a way past that particular obstruction. Their joint not-all-equal relation can have a simpler coordinate description.

## A lower bound that every affine basis must respect

Work in an affine Boolean solution space with latent coordinate vector \(t\in\mathbb F_2^r\). A strict clause whose three literal linear parts are independent has a three-dimensional normal space \(V\) in the dual space. Literal negations and the chosen affine base point change only its constant offsets.

Suppose a coordinate cut fixes affine linear forms whose linear parts span \(W\), with \(\dim W=b\). A nonempty branch is a coset of \(\ker W\). The rank of the three clause forms after restriction is

\[
\dim V-\dim(V\cap W).
\]

This follows because restriction to \(\ker W\) kills exactly the dual vectors in \(W\). If \(V\cap W=\{0\}\), the three literal values are independently surjective on every branch coset. The clause remains nonconstant and rejects exactly one eighth of that coset.

Such a factor cannot be represented by a conjunction of binary clauses on the same free variables after an invertible affine coordinate change. Every nontrivial binary clause rejects at least one quarter of the fiber. The zero set of a conjunction is the union of these rejected sets, so it cannot have size one eighth. The argument also permits each binary literal to be an affine expression. Introducing new existentially quantified auxiliary variables changes this representation requirement.

Now find \(m\) clause normal spaces \(V_1,\ldots,V_m\), each of dimension three, whose sum is direct. If all original factors are to become binary on the branch fibers, \(W\) must intersect each \(V_i\) nontrivially. Choose a nonzero \(w_i\in W\cap V_i\). Directness makes the \(w_i\) independent. Consequently

\[
b\ge m.
\]

A certificate consists of the \(m\) triples of normal vectors. Gaussian elimination checks that their combined rank is \(3m\). A greedy scan that adds a triple only when it raises the rank by three produces a valid certificate in polynomial time. The certificate need not maximize \(m\).

This concerns the specified factor-by-factor reduction. A solver can terminate earlier on an inconsistent branch or use a different exact rule. A linear parameter lower bound by itself gives no running-time lower bound for a general SAT solver.

## The chain has an exact linear cut parameter

The previous chain formula forbids three consecutive bits from being all zero or all one:

\[
F_n=\bigwedge_{i=1}^{n-2}
 (x_i\lor x_{i+1}\lor x_{i+2})
 \land(\neg x_i\lor\neg x_{i+1}\lor\neg x_{i+2}).
\]

Choose the positive clauses on the disjoint triples starting at \(1,4,7,\ldots\). Their normal spaces sum directly. Thus the minimum number of fixed affine coordinates needed for the per-original-clause binary promise is at least \(\lfloor n/3\rfloor\), over all affine bases. Fixing \(x_3,x_6,x_9,\ldots\) attains this bound because every consecutive triple contains one selected bit.

At \(n=120\), this static parameter is exactly 40. The earlier left-to-right sweep already solves the chain with at most four boundary states.

Merge each complementary pair into a single signed not-all-equal factor. Set

\[
y_i=x_i\oplus x_{i+1},\qquad i=1,\ldots,n-1.
\]

Together with the anchor \(x_1\), these are invertible affine coordinates. Each merged factor is now

\[
\operatorname{NAE}(x_i,x_{i+1},x_{i+2})
 \iff y_i\lor y_{i+1}.
\]

The entire chain becomes binary with zero coordinate fixings. The new procedure returns a checked 120-bit witness through 118 binary clauses. This example shows why a bound for one factorization can coexist with an easier representation after merging factors.

The binary strings \(y\) avoid consecutive zeros, so their number is \(F_{n+1}\), with \(F_0=0,F_1=1\). The anchor has two values. The exact count is therefore \(2F_{n+1}\), recovering the golden-ratio growth in the original experiment.

## Transport the consistency into graph cycles

For a signed triple with literals \(\ell_a=x_a\oplus s_a\), \(\ell_b=x_b\oplus s_b\), \(\ell_c=x_c\oplus s_c\), complementary clauses are precisely

\[
\operatorname{NAE}(\ell_a,\ell_b,\ell_c)
\iff(\ell_a\oplus\ell_b)\lor(\ell_b\oplus\ell_c).
\]

Choose the two graph edges \((a,b),(b,c)\), and let \(y_{uv}=x_u\oplus x_v\). The right side becomes an ordinary signed binary clause on the two edge bits. The code sorts the three vertex identifiers and always chooses the two consecutive edges, so the construction is deterministic.

Edge values lift to vertex values exactly when their XOR around every graph cycle is zero. Necessity follows because each vertex occurs twice around a cycle. For sufficiency, choose a root value in each component and propagate along a spanning tree. Every other edge then agrees precisely when the corresponding fundamental-cycle equation holds.

The number of independent cycle equations in a component is \(|E|-|V|+1\). This gives exact polynomial procedures for the following classes with the chosen skeleton.

| Skeleton component | Remaining problem | Procedure |
|---|---|---|
| Tree | Binary clauses | Binary resolution sweep |
| One independent cycle | Binary clauses and one XOR equation | The preceding one-XOR algorithm |

The [implementation](difference_transport.py) decomposes by graph component. A binary contradiction proves UNSAT at any cycle rank. A binary-consistent component with more than one independent cycle returns UNKNOWN. All successful component edge assignments are lifted to vertex values and checked against every original clause.

The run time is polynomial on every fully supported forest/unicycle input. Sparse identifiers are compactly represented throughout. The solver imports the preceding `3sat-boundary-tilings` directory for its exact binary and one-XOR routines.

## A cycle can reject a false relaxed witness

One four-vertex control uses two triple supports, \((1,2,3)\) and \((1,3,4)\). Its skeleton contains the triangle \(1,2,3\) and the pendant edge \(3,4\). Three signed factors force \(y_{12}=y_{23}=1\). Two more force \(y_{13}\) while leaving \(y_{34}\) free.

When \(y_{13}=0\), a vertex lift exists. When \(y_{13}=1\), the binary clauses still have a model, but the triangle equation \(y_{12}\oplus y_{23}\oplus y_{13}=0\) fails. The exact transported problem is UNSAT. The one-XOR procedure distinguishes both cases.

Seven positive NAE constraints on the lines of the Fano plane supply a multicycle control. Exhaustive checking of its 128 vertex assignments gives UNSAT. Assigning every edge difference to one satisfies the binary relaxation. The deterministic skeleton has 14 edges, seven vertices and eight independent cycles. The current procedure returns UNKNOWN on this case.

## Reproduce

Run `python3 -B run_difference.py --verify` from this directory. It reconstructs [difference_results.json](difference_results.json).

* All 256 subsets of the eight signed NAE factors on the two-triple unicycle topology are checked against truth tables. The answers are 207 SAT and 49 UNSAT.
* Another 300 seeded signed NAE inputs give 91 SAT, 24 UNSAT and 185 UNKNOWN. Exhaustive truth tables check every conclusive answer. The unknown cases include 115 SAT and 70 UNSAT inputs.
* The six-bit subspace audit visits every conditioned subspace of dimensions zero, one and two, a total of \(1+63+651\) spaces. For two direct-sum three-dimensional clause spaces, no one-dimensional conditioned space meets both. Exactly 49 two-dimensional spaces do. All 5,462 clause/fiber rank checks agree with the restriction formula.
* The 120-bit chain, consistent and frustrated triangle, Fano plane, sparse identifiers near \(10^{20}\), and unpaired-input behavior are included as explicit controls.

The remaining general question concerns the interactions carried by many independent cycle equations, together with representations that can compress or refactor those interactions efficiently.
