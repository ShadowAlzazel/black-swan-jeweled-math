# Coupled petals, golden eigenvalues and exact phase cancellation

The preceding flower count integrated independent petals. Here the visible petal bits interact along a forest or a simple cycle. One global parity equation still requires only two exact sum-product calculations. The boundary messages stay two-dimensional because of the graph structure.

At each vertex \(i\), take a visible bit \(x_i\) and private bits \(u_i,v_i\), with the strict clause \(x_i\lor u_i\lor v_i\). Integrating the private bits gives weights

\[
w_i(0)=3,\qquad w_i(1)=4.
\]

Put any binary relation \(B_{ij}(x_i,x_j)\) on each graph edge. For the required parity \(\bigoplus_{i\in S}x_i=p\), define

\[
Z_s=\sum_x\prod_iw_i(x_i)\,s^{[i\in S]x_i}
             \prod_{ij}B_{ij}(x_i,x_j),\qquad s\in\{+1,-1\}.
\]

Euler's identity gives the exact parity indicator through \((-1)^x=e^{i\pi x}\), hence

\[
N_p=\frac{Z_{+1}+(-1)^p Z_{-1}}2.
\]

The calculation uses integers throughout. A negative phase contribution is allowed. The final counts are nonnegative integers.

## A forest carries each channel with two numbers

Root each component and eliminate its leaves. For one fixed phase \(s\), let \(Q_i(a)\) be the weighted sum of assignments in the subtree at \(i\), conditional on \(x_i=a\). Then

\[
Q_i(a)=w_i(a)s^{[i\in S]a}
       \prod_{j\text{ child of }i}
       \left(\sum_{b=0}^1B_{ij}(a,b)Q_j(b)\right).
\]

At each root sum its two values, then multiply across components. An edge carries a pair of integers. Two channel evaluations use \(O(|V|+|E|)\) arithmetic operations. The integer bit lengths remain polynomial in the encoded nonnegative integer weights and graph size. This holds for arbitrary ordered \(2\times2\) edge tables, including asymmetric implications and relations excluding all assignments.

This is an exact specialization of the established sum-product algorithm on cycle-free factor graphs. Fourier transformations of partition functions fit the normal-factor-graph framework. [Kschischang, Frey and Loeliger](https://www.isiweb.ee.ethz.ch/papers/arch/aloe-2001-1.pdf) [Forney and Vontobel](https://arxiv.org/abs/1102.0316)

## A cycle ties the golden ratio to cube roots of unity

On a simple cycle, number the vertices \(0,\ldots,m-1\) and take \(B_i\) on the ordered edge from \(i\) to \(i+1\bmod m\). Set

\[
D_i(s)=\operatorname{diag}\!\left(w_i(0),\,w_i(1)s^{[i\in S]}\right).
\]

Expanding the trace over its matrix indices yields

\[
Z_s=\operatorname{tr}\!\left(D_0(s)B_0D_1(s)B_1\cdots
                                  D_{m-1}(s)B_{m-1}\right).
\]

Again there are two channels of \(2\times2\) matrices. The trace closes the final edge exactly. It requires no iterative message approximation.

For unweighted vertex covers, \(w_i=(1,1)\), \(S=V\), and every edge requires \(x_i\lor x_{i+1}\). The two transfer matrices are

\[
T_+=\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
T_-=\begin{pmatrix}0&1\\-1&-1\end{pmatrix}.
\]

Their eigenvalues are respectively \(\varphi,-\varphi^{-1}\) and
\(e^{2\pi i/3},e^{-2\pi i/3}\). Therefore

\[
Z_+=L_m,\qquad
Z_-=\begin{cases}2&3\mid m,\\-1&3\nmid m,\end{cases}
\qquad
N_p=\frac{L_m+(-1)^p Z_-}{2},
\]

where \(L_0=2,L_1=1,L_m=L_{m-1}+L_{m-2}\) are the Lucas numbers. The golden ratio controls the total count, and a complex rotation of order three controls the parity correction.

## Private petals give another exact complex pair

Restoring the local weights \(3,4\) changes the matrices to

\[
T_+=\begin{pmatrix}0&3\\4&4\end{pmatrix},\qquad
T_-=\begin{pmatrix}0&3\\-4&-4\end{pmatrix}.
\]

The ordinary eigenvalues are \(6,-2\). The phase eigenvalues are
\(-2+2i\sqrt2,-2-2i\sqrt2\). Put \(a_m=\operatorname{tr}(T_-^m)\). Its integer recurrence is

\[
a_0=2,\quad a_1=-4,\quad a_m=-4a_{m-1}-12a_{m-2}.
\]

The exact number of visible and private assignments with parity \(p\) is

\[
N_p=\frac{6^m+(-2)^m+(-1)^p a_m}{2}.
\]

At \(m=10\), the even and odd counts are respectively 29,986,816 and 30,480,384. Direct enumeration of the weighted visible bits checks these values, and enumeration of the actual private bits checks the reduction for \(m=3,4,5,6\).

The model includes binary edge constraints and a parity row. Padding each binary clause \(D\) with \((D\lor g)\land(D\lor\neg g)\) gives strict 3SAT with two guard extensions for every satisfying edge clause. That known multiplicative factor must be retained when comparing model counts. A chain of strict three-bit XOR gadgets represents the global parity with unique auxiliary extensions.

## A zero count can be exact cancellation

Require equality on every edge of a cycle of even length. The only visible assignments are all zero and all one. Both have even parity. With petal weights,

\[
Z_+=Z_-=3^m+4^m,\qquad N_1=0.
\]

Replacing one equality by inequality creates a frustrated cycle and gives \(Z_+=Z_-=0\), with both parity counts zero. These are different mechanisms for an UNSAT parity selection, both detected by the same exact contraction.

The supplied script checks the distinction at \(m=12\). It also handles arbitrary parity supports and repeated support entries, which cancel in pairs.

## Evidence and remaining interaction cost

Run `python3 -B run_phase.py --verify` to reproduce [phase_results.json](phase_results.json). The code is in [phase_tree.py](phase_tree.py), and the checks are in [run_phase.py](run_phase.py).

* Every visible assignment on cycles of sizes 3–10 is checked for both unweighted and private-petal models.
* The actual private-bit clauses are exhaustively evaluated on cycles of sizes 3–6.
* Independent enumeration checks 160 random forests and 121 random cycles with arbitrary ordered relations, weights and parity supports. The comparisons include 314 zero counts across their two parity selections.
* Cycles of sizes 120 and 1,000 agree with the proved integer recurrences.
* Empty graphs, repeated parity variables and forest rejection of a cyclic input are checked explicitly.

The reason for the polynomial bound is the small interface in a forest or a simple cycle after integrating private petals. The phase expansion for one global parity uses two channels on any graph, but evaluating either channel on a general graph can still require a large contraction. With several independent parity rows the direct character expansion has \(2^r\) channels for rank \(r\). Any further compression requires control of their interactions. These formulas connect golden ratios and complex phases to exact constrained counts while keeping the structural condition explicit.
