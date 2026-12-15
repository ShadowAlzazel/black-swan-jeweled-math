# Four determinants for exact cost counts on a torus

The planar matching method uses face checks to enforce cycle consistency. On a torus the two winding directions also matter. A separate route computes the entire signed pair-cost spectrum using **four Kac–Ward determinants**. The matrix dimension grows with the number of edges in the given toroidal embedding. This method works across both periodic directions without retaining a column of vertex assignments as a dynamic-programming state.

The implementation supports flat rectangular square grids and the same grids with a northeast diagonal in each cell. Both periodic dimensions must be at least three. It uses the available straight-line embedding on the torus. Costs may be signed integers, and a missing edge cost is treated as zero.

## Turn energy into a holomorphic polynomial

Assign \(s_v=(-1)^{x_v}\) at every vertex. If a pair has costs \(c_e(0)\) and \(c_e(1)\) for equal and different endpoints, subtract their minimum first and record it in a global cost offset. The normalized pair costs are nonnegative. For the variable \(t\), use

\[
a_e(t)=\frac{t^{c_e(0)}+t^{c_e(1)}}2,\qquad
b_e(t)=\frac{t^{c_e(0)}-t^{c_e(1)}}2.
\]

Each normalized edge contributes \(a_e(t)+b_e(t)s_us_v\). On expanding the product and summing over spins, only even edge sets survive. A set is even if it has even degree at every vertex. The normalized generating polynomial is

\[
Z(t)=2^{|V|}\sum_{F\ {\rm even}}\prod_{e\notin F}a_e(t)\prod_{e\in F}b_e(t).
\]

The coefficient counts assignments and is therefore a nonnegative integer. Its exponent plus the recorded offset is the original cost. If \(D=\sum_e\max(c_e(0),c_e(1))\), the degree is at most \(D\). For signed NAE factors, count equal literal pairs as in the planar experiment. Each NAE factor contributes one for satisfaction and three for violation, so total pair cost equals \(m+2\,\mathrm{violations}\) for \(m\) factors. This pins all relevant exponents and bounds \(D\) by \(3m\).

## Four spin sectors, with one minus sign

Choose a straight horizontal and vertical winding cycle as a homology basis. Write \(h=(h_x,h_y)\) for the homology of an even edge set, represented by the parities of its two seam crossings. In the constant tangent frame, a straight winding cycle has rotation zero and quadratic-form value one. Consequently the four spin structures have quadratic forms

\[
q_{\alpha,\beta}(h)=h_x+h_y+h_xh_y+\alpha h_x+\beta h_y
\quad\text{over }\mathbb F_2,
\qquad(\alpha,\beta)\in\mathbb F_2^2.
\]

For the transition from an oriented edge \(e\) to a consecutive edge \(f\) other than its reverse, place the phase \(e^{i\theta(e,f)/2}\) on the entry. The \((\alpha,\beta)\) twist multiplies the row phase by \((-1)^{\alpha h_x(e)+\beta h_y(e)}\), where the row edge can cross either or both seams. The Kac–Ward theorem identifies the determinant square root, normalized to be \(+1\) when all edge variables are zero, with the signed even-edge-set polynomial. Its sign on \(F\) is \((-1)^{q_{\alpha,\beta}([F])}\). [Cimasoni, A generalized Kac–Ward formula, Theorem 2.1](https://arxiv.org/abs/1004.3158)

Use \(b_e/a_e\) as the input edge variables and multiply the resulting square root by \(\prod_e a_e\). Denote the four scaled roots by \(Q_{00},Q_{10},Q_{01},Q_{11}\). The combination

\[
Z(t)=2^{|V|-1}(-Q_{00}(t)+Q_{10}(t)+Q_{01}(t)+Q_{11}(t))
\]

follows because the indicated signed sum of the four signs is exactly two in each homology sector. In particular, the ordinary average of the four roots would discard all nonzero homology sectors. That average answers a different counting question. The minus sign is the genus-one Arf correction.

## Extract the exact polynomial rather than a numerical branch

Write \(U_{\alpha,\beta}\) for the transition phase matrix, and let diagonal matrices \(A\) and \(B\) carry \(a_e\) and \(b_e\) on both oriented copies of each edge. Then

\[
Q_{\alpha,\beta}^2=\det(A-BU_{\alpha,\beta}).
\]

The polynomial matrix remains evaluable at points where \(a_e=0\). At \(t=1\), \(A=I\) and \(B=0\), and each \(Q_{\alpha,\beta}(1)=1\). Recover the square root as a polynomial in \(s=t-1\) with that constant term. The recurrence from squaring determines each new coefficient by division by two. A check squares the result back to all \(2D+1\) determinant coefficients. This normalization removes the ambiguity that would occur when taking unrelated numerical square roots at sample points.

For the square and triangular grids every half-angle phase is a power of \(\zeta_{16}\). The code works modulo primes \(p\equiv 1\pmod {16}\), which contain a primitive 16th root of unity. It evaluates the four determinants at \(s=0,1,\ldots,2D\), interpolates, recovers the four formal roots and translates back to \(t\). Modular multiplication uses signed 64-bit integers with primes below \(2^{30}\), so each multiplication and subtraction is exact. The Chinese remainder step stops when its modulus exceeds \(2^{|V|}\), the maximum possible value of one coefficient. All coefficients then lift uniquely, and their sum is checked against \(2^{|V|}\).

With polynomially bounded \(D\), the determinant route gives polynomial bit cost on these supplied flat embeddings. To state this without any modular backend limits, perform the same interpolation and determinant calculations exactly in the fixed number field \(\mathbb Q(\zeta_{16})\). The input evaluation points are at most \(2D+1\), so the powers and the exact determinant minors have polynomial bit lengths. The dense elimination implementation uses \(O(D|E|^3)\) field operations per prime, with \(O(D^2)\) scalar operations for interpolation, formal square roots and recentering. The reference implementation rounds up the number of CRT primes to meet the coefficient bound and explicitly caps the prime size. For arbitrarily large binary-encoded weights, the dependence on \(D\) is pseudopolynomial. For NAE-derived weights \(D\le3m\).

This particular implementation returns exact counts and minima. An optimum assignment could also be reconstructed by pinning spanning-tree edge differences one at a time and repeating the test. For example, add a penalty above \(D\) for the forbidden value of a pinned edge, keeping the same embedding. This gives a polynomial decision self-reduction to a witness on these bounded-weight inputs. The witness reconstruction is separate from the included counting code.

## The silver ratio is an eigenvalue of a turn block

For the homogeneous square torus, let \(x\) denote the common Kac–Ward edge variable \(b_e/a_e\). In the four momentum components for the oriented directions east, north, west and south, the nonbacktracking turn matrix factors into \(D_{r,s}U\), with

\[
D_{r,s}=\operatorname{diag}(r,s,r^{-1},s^{-1}),\qquad
U=\begin{pmatrix}
1&\zeta_8&0&\zeta_8^{-1}\\
\zeta_8^{-1}&1&\zeta_8&0\\
0&\zeta_8^{-1}&1&\zeta_8\\
\zeta_8&0&\zeta_8^{-1}&1
\end{pmatrix}.
\]

Here \(\zeta_8=e^{i\pi/4}\). The diagonal matrix records the step in each direction and \(U\) records the half-angle of the subsequent turn. Plane waves on the rectangular cover give these blocks. In twist sector \((\alpha,\beta)\), the allowed momenta obey \(r^{\text{width}}=(-1)^\alpha\) and \(s^{\text{height}}=(-1)^\beta\). These conditions reproduce the row signs when an edge crosses the corresponding seam.

At \(r=s=1\), the four eigenvalues of the circulant \(U\) are \(1+2\operatorname{Re}(\zeta_8 i^j)\), \(j=0,1,2,3\), hence

\[
1+\sqrt2,\quad 1+\sqrt2,\quad 1-\sqrt2,\quad 1-\sqrt2.
\]

The zero-momentum determinant is \((1-2x-x^2)^2\). Its positive zero is \(x=\sqrt2-1\), the reciprocal of the silver-ratio eigenvalue \(1+\sqrt2\). No spectral fitting is involved.

For general \(r,s\) put \(A=r+r^{-1}+s+s^{-1}\). The determinant is

\[
\det(I-xD_{r,s}U)=(1+x^2)^2-Ax(1-x^2).
\]

One way to check it is to sum the principal minors. The trace is \(A\). An adjacent pair of directions has minor zero because its turn phases multiply to one. The two opposite pairs each contribute one. A three-direction minor of \(U\) is \(-1\), and the corresponding product of three diagonal factors is the inverse of the omitted factor. Their sum is \(-A\). Finally \(\det(D_{r,s}U)=1\) by the four zero-momentum eigenvalues and \(\det D_{r,s}=1\). The replay checks the full torus determinant against its 16 block factors in all four twists at five exact field points on a 4×4 torus.

## The spectral circles and a holomorphic map

For physical momenta \(|r|=|s|=1\), \(A\in[-4,4]\). Put \(F(x)=2x/(1-x^2)\). The block determinant vanishes precisely when \(F(x)+F(x)^{-1}=A/2\). The excluded denominators \(x=0,\pm1\) are never block zeros. Thus the mode zeros lie above \(|F(x)|=1\), which is the union

\[
|x-1|=\sqrt2\qquad\text{or}\qquad |x+1|=\sqrt2.
\]

These circles contain the finite sampled mode zeros. Their entire union is obtained as the allowed momentum parameters range continuously. Their intersections \(x=\pm i\) correspond to \(A=0\).

The rational map \(F\) is also the preceding two-edge defect ratio rotated by a quarter turn. If \(R_2(z)=2z/(1+z^2)\), then \(F(x)=-iR_2(ix)\). It is conjugate to squaring by \(x\mapsto(1+ix)/(1-ix)\). Its Julia set is the real axis with infinity on the Riemann sphere, while its superattracting fixed points \(\pm i\) are at the intersections of the spectral circles. The reciprocal silver ratio is preperiodic,

\[
\sqrt2-1\ \longmapsto\ 1\ \longmapsto\ \infty\ \longmapsto\ 0\ \longmapsto\ 0,
\]

where \(F'(0)=2\). The silver ratio itself begins the corresponding orbit at \(1+\sqrt2\mapsto-1\).

The block zeros describe a single spin sector before the signed sum. For homogeneous costs \((0,1)\), \(x=(1-t)/(1+t)\). The finite physical polynomial \(Z(t)\) is strictly positive at every real \(t>0\), including the value corresponding to the positive reciprocal-silver mode zero. The exact SAT criterion concerns the zero-violation coefficient of the full physical polynomial.

## Controls and scope

Run `python3 -B run_kw.py --verify` with NumPy available. The tests compare full coefficient arrays against truth tables for all four seam twists on each 3×3 geometry, eight seeded signed-cost instances, and two strict signed NAE fixtures. Truth tables are a check on small inputs. The solver itself uses determinants.

The larger control is a 6×5 periodic square grid with both winding preferences twisted. Each horizontal row needs at least one horizontal repair, and each vertical column needs at least one vertical repair. These two disjoint sets of edge costs force a cost of at least \(5+6=11\). The all-zero assignment attains it by cutting the two seams. The determinant coefficients sum to \(2^{30}\), and the minimum is 11. This test requires two CRT moduli.

The theorem on a supplied genus-\(g\) embedding uses \(4^g\) spin sectors. A torus keeps that number at four while the dimensions grow. This only calls for polynomial work once the needed embedding and compatible pair objective are available. The outstanding \(P=NP\) transformation would have to produce such a tractable representation on unrestricted inputs and preserve both SAT and UNSAT. [General surface formula](https://arxiv.org/abs/1004.3158)
