# Positive local reweighting can require quadratic genus

For every pair \(1\le i<j\le n\), give the variables \(x_i,x_j\) a private bit \(p_{ij}\) and impose

\[
(x_i\lor x_j\lor p_{ij})\land
(\neg x_i\lor\neg x_j\lor\neg p_{ij}).
\]

The two clauses are the not-all-equal constraint on that triple. Every assignment of the \(x_i\) extends. Equal values of \(x_i,x_j\) force the opposite value of \(p_{ij}\). Unequal values leave \(p_{ij}\) free. Thus feasibility can be decided immediately. The number of complete assignments is exactly

\[
\#F_n=\sum_{k=0}^{n}\binom nk 2^{k(n-k)}.
\]

Here \(k\) is the number of visible ones. The exponent counts the crossing pairs whose private bits are free. The formula uses \(n+1\) terms with polynomial bit length in the explicit size of \(F_n\).

## Independent positive clause weights

Write a Boolean variable as a spin \(S\in\{-1,1\}\), with \(S=1\) representing true. The all-positive clause contributes the penalty

\[
\frac{u_{ij}}8(1-S_i)(1-S_j)(1-P_{ij}).
\]

Its all-negative partner contributes the same expression with all three signs reversed and weight \(v_{ij}\). Require all weights to be strictly positive. This preserves the zero set of their summed violation penalties.

The coefficient of \(S_i S_j P_{ij}\) is \((v_{ij}-u_{ij})/8\). No other term uses this triple. The coefficients of the multilinear spin expansion are unique because the spin monomials are orthogonal on the uniform Boolean cube. Therefore cancellation of every cubic term requires \(u_{ij}=v_{ij}\) on each private pair.

Once the cubic terms vanish, the common weight \(w_{ij}\) gives

\[
\frac{w_{ij}}4(1+S_iS_j+S_iP_{ij}+S_jP_{ij}).
\]

In particular the coefficient of \(S_iS_j\) is strictly positive. No factor from another pair contains both \(S_i,S_j\). Hence every visible pair remains an edge of the quadratic interaction graph, which contains \(K_n\). An independent spin flip multiplies each coefficient by a sign and leaves its support intact. An anchor used to represent fields leaves the clique intact. The same argument covers positive weights applied directly to the NAE factors.

## Every local edge choice also keeps the genus obstruction

In the earlier signed difference construction, each triple can supply any spanning pair of its three available edges. For each pair \(i,j\), either the old edge \(x_ix_j\) is selected, or the selected edges contain the path \(x_i,p_{ij},x_j\). Keep just one such path per pair. Their intermediate vertices are distinct, so the chosen graph contains a subdivision of \(K_n\). Allowing different edge choices for the two partners still leaves a subdivision.

Any embedding of that subdivision induces an embedding of \(K_n\) by suppressing its degree-two intermediate vertices. For \(n\ge3\), a minimum-genus orientable embedding of \(K_n\) is cellular. This follows by taking a regular neighborhood of the embedded graph and capping each boundary component. Each face boundary in that cellular embedding has length at least three. Since each edge is traversed twice around the faces, Euler's formula gives

\[
\binom n2\le 3n-6+6g,
\qquad g\ge\left\lceil\frac{(n-3)(n-4)}{12}\right\rceil.
\]

This lower bound is enough for the obstruction. It is also the exact orientable genus of \(K_n\) by the complete-graph embedding theorem. The first example above the torus bound is \(n=8\), whose clique requires genus at least two. The bound grows quadratically in \(n\), which is linear in the number of strict clauses up to constant factors. Subdividing edges alone cannot lower it. [Ringel and Youngs](https://doi.org/10.1073/pnas.60.2.438)

The genus bound concerns the positive clause sum and the local difference constructions specified here. Eliminating the private variables first gives the identically true projected relation on the visible bits. This example separates the cost of a representation from the feasibility of the formula it represents. For uniform penalties, a stronger exact elimination keeps the entire defect-generating polynomial

\[
Z_n(z)=\sum_{k=0}^{n}\binom nk\,2^{k(n-k)}
(1+z)^{\binom{n}{2}-k(n-k)}.
\]

Each equal visible pair has one private assignment with zero violations and one with one violation. A crossing pair has two zero-violation completions. Thus \(Z_n(0)=\#F_n\), while \(Z_n(1)=2^{n+\binom n2}\) counts all assignments to the original variables. The \(n+1\) Hamming-weight classes make this exact polynomial computable even when the graph has large genus.

## In four dimensions, every loop can be filled

There is an exact way to remove all topological loop conditions from an arbitrary signed interaction graph. Draw its vertices on the moment curve \(t\mapsto(t,t^2,t^3)\) in \(\mathbb R^3\). Four distinct moment-curve points are affinely independent by the Vandermonde determinant, so two nonincident graph edges drawn as straight segments cannot meet. Regard the entire drawing as lying at fourth coordinate zero. Put an apex \(a\) at fourth coordinate one and add the triangle \(auv\) for each edge \(uv\). Slicing at a fixed fourth coordinate below one gives a scaled copy of the original embedded graph. The resulting cone is an embedded, contractible triangle complex in \(\mathbb R^4\).

With proposed edge differences \(y\), the face checks are

\[
y_{uv}\oplus y_{au}\oplus y_{av}=0.
\]

These checks suffice for a global spin lift. Set the apex bit to zero and the bit at \(v\) to \(y_{av}\). Conversely every original spin assignment extends with precisely those radial differences. Each new radial edge can carry zero cost. The minimum weighted disagreement on the cone is then exactly the original minimum.

The new difficulty is visible in the dual. In a surface, selecting a repair edge flips at most two face parities. In the cone, flipping the radial edge \(av\) flips the checks of all \(\deg_G(v)\) original edges incident to \(v\). The dual uses hyperedges that flip several face bits as one operation.

One such operation of arity four has the marked-face parity relation \(\{0000,1111\}\). An ordinary graph with freely selectable edges and fixed parities on unmarked vertices cannot realize this relation on four marked vertices by projection. A prescribed parity pattern is attainable precisely when the number of odd vertices in each connected component is even. Necessity follows by counting the selected endpoints. For sufficiency, pair the odd vertices in that component and take the symmetric difference of paths connecting the pairs.

Thus each component imposes just one XOR constraint on its marked vertices. If \(0000\) and \(1111\) are both allowed, the parity required of each component's marked group is even and each such group has even size. The four marked vertices therefore form either one group of four or two groups of two. These possibilities admit eight or four patterns respectively. Both exceed the required two patterns. The obstruction concerns free edge selection with prescribed internal parities. The cone moves the difficulty from global topology into the arity of the local parity operator.

## Reproduce

Run `python3 -B geometry_limits.py`. The script compares the polynomial with independent exhaustive evaluations on the smallest examples, checks every local edge choice for \(n=4\), and prints exact genus lower bounds and feasibility counts for larger examples. It also checks the cone lift and enumerates the ordinary-graph parity projections that contain \(0000\) and \(1111\).
