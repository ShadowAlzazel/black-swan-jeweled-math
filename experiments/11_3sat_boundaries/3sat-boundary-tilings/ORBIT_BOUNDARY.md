# A flower of interchangeable petals

The same boundary can have exponentially many labelled continuation rows and a small exact aggregate. This example makes the required symmetry explicit, shows how one local clause changes the quotient, and evaluates the aggregate using the identity \(e^{i\pi}=-1\).

## Three states from a wide clause and one affine row

Take \(m\ge2\) processed bits \(x_1,\ldots,x_m\), with future bits \(w,z\), and define

\[
F_m(x;w,z)=
\left[\bigoplus_{i=1}^{m}x_i=w\right]
\land(x_1\lor\cdots\lor x_m\lor z).
\]

This is a boundary formula in the affine-plus-clause language obtained after interior projection. For this experiment the wide clause and affine row are retained symbolically. The future variable names stay fixed.

The \(2^m\) past assignments give exactly three live rows.

| Processed assignment | Future requirement | Multiplicity |
|---|---|---:|
| All zero | \(w=0,\ z=1\) | \(1\) |
| Nonzero, even parity | \(w=0\) | \(2^{m-1}-1\) |
| Odd parity | \(w=1\) | \(2^{m-1}\) |

Therefore \(\#F_m=2^{m+1}-1\). If two additional future bits \(u,v\) are free, the count is \(4(2^{m+1}-1)\), with the same three rows. One can update the signature by remembering parity and whether a one has appeared. Symmetry supplies equal residual functions here, which permits ordinary weighted state merging.

## One local clause requires a refinement

Add the strict clause \(x_1\lor u\lor v\). For \(m\ge3\), the correct boundary has five live rows. The all-zero case remains one row. Each nonzero parity class splits according to \(x_1\), because \(x_1=0\) forces \(u\lor v\), while \(x_1=1\) satisfies the new clause.

For example, with variables ordered \(x_1,x_2,x_3\), the assignments \((1,1,0)\) and \((0,1,1)\) had the same positive-even row. The future \((w,z,u,v)=(0,1,0,0)\) accepts the first and rejects the second. Reusing the old quotient after adding the clause would lose this distinction.

The five multiplicities are \(1,\ 2^{m-2}-1,\ 2^{m-2},\ 2^{m-2},\ 2^{m-2}\), respectively. Their numbers of future completions are \(3,6,6,8,8\). It follows that the new total is

\[
3+6(2^{m-1}-1)+8\cdot2^{m-1}=7\cdot2^m-3.
\]

At \(m=2\), the class with multiplicity \(2^{m-2}-1\) is empty, giving four rows.

## A private petal at every position

Give every position two private future bits and impose

\[
H_m(x;w,z,u,v)=F_m(x;w,z)
\land\bigwedge_{i=1}^m(x_i\lor u_i\lor v_i).
\]

All \(2^m\) past assignments now have different live rows. For two distinct assignments, choose an index \(i\) at which one has \(x_i=1\) and the other has \(x_i=0\), exchanging their roles if needed. Set \(u_i=v_i=0\), set every other \(u_j=1\), choose \(z=1\), and choose \(w\) to be the first assignment's parity. The first row accepts. The other fails either its parity requirement or its \(i\)-th petal.

This obstruction also survives complex linear changes of basis when the entire labelled relation must cross one index. At \(z=1\), sum the pair of columns indexed by \(w=0\) and \(w=1\) for each fixed petal assignment. The resulting matrix is

\[
A^{\otimes m},\qquad
A=\begin{pmatrix}0&1&1&1\\1&1&1&1\end{pmatrix}.
\]

The columns correspond to \((u_i,v_i)=(0,0),(0,1),(1,0),(1,1)\). The two rows correspond to \(x_i=0,1\). Matrix \(A\) has rank two over every field, so the full labelled relation has rank \(2^m\).

An exact aggregate can still exploit the petal factorization. At each \(i\), \(x_i=0\) has three choices for its future pair and \(x_i=1\) has four. The output \(w\) is uniquely determined. The bit \(z\) has two choices except when every \(x_i\) is zero, where it has one. Hence

\[
\#H_m=2(3+4)^m-3^m=2\cdot7^m-3^m.
\]

If \(w=p\) is fixed, apply the exact parity indicator

\[
\left[\bigoplus_i x_i=p\right]
=\frac{1+(-1)^p\prod_i(-1)^{x_i}}2.
\]

Since \((-1)^x=e^{i\pi x}\), there are two product evaluations, one with local sum \(3+4=7\), the other with \(3-4=-1\). After accounting for \(z\), the exact count is

\[
N_p=7^m+(-1)^{p+m}-[p=0]\,3^m.
\]

Only integer arithmetic is needed to evaluate the formula. The complex phase interpretation explains the cancellation without introducing numerical approximation.

The whole formula is invariant under simultaneous permutations of the labelled triples \((x_i,u_i,v_i)\). Such a permutation moves future names as well as past names. Row equivalence for fixed future names therefore gives \(2^m\) types, while aggregate contraction can exploit the independent petals and the one shared parity equation. This family demonstrates a large gap between those two computational tasks. Extra constraints joining different petals require an additional argument to preserve the factorization.

## Exact checks

Run `python3 -B orbit_boundary.py --verify` from this directory to rebuild and compare [orbit_results.json](orbit_results.json). The script uses the standard library.

* The base and single-clause variants are exhaustively checked for \(m=2,\ldots,10\), including every future assignment.
* The all-petals variant is exhaustively checked for \(m=1,\ldots,5\), including the counts with \(w=0\) and \(w=1\).
* The local counterexample is checked with the same future variable labels in both rows.
* The entries at \(m=12,40,120\) evaluate the proved closed forms. They are recorded separately from the exhaustive checks.

The construction gives a three-row quotient, an exact refinement after a local change, and an exponentially large labelled boundary with an efficiently evaluable aggregate. A general polynomial bound would need to control the interactions that prevent local factors from separating.
