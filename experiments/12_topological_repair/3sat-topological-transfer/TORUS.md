# Two seams the faces cannot see

The planar solver from the preceding experiment used odd face parities to locate frustrated regions. On a torus, that local information leaves two independent bits unresolved. The new solver keeps those bits in the closing boundary condition of an exact transfer matrix.

On a square \(60\times5\) torus, put preferred difference \(1\) on both wraparound seams and \(0\) everywhere else. Every one of the **300 faces has even XOR**. Going horizontally or vertically around the torus has XOR \(1\). The preferred labels therefore require a spin configuration that changes sign after one lap in either direction. With genuine periodic spins they incur **65** units of repair.

| Requested sector \((a,b)\) | Horizontal cost | Vertical cost | Exact minimum |
|---|---:|---:|---:|
| \((0,0)\) | 5 | 60 | 65 |
| \((0,1)\) | 5 | 0 | 5 |
| \((1,0)\) | 0 | 60 | 60 |
| \((1,1)\) | 0 | 0 | 0 |

The \(00\) sector is the original Boolean optimization. The other sectors are diagnostic boundary conditions. They identify the lost information and quantify its cost. This extends the local-face analysis using the two noncontractible generators distinguished in the toroidal Ising model. [Barahona, 1982](https://doi.org/10.1088/0305-4470/15/10/028)

## Why there are exactly two extra checks

Let \(h(x,y)\) and \(v(x,y)\) record horizontal and vertical edge bits. Coordinates wrap modulo the two side lengths. An edge label \(x_u\oplus x_v\) has XOR zero on every closed walk. Thus face checks and both winding checks are necessary.

For sufficiency, assume all square faces are even and the winding values on row zero and column zero vanish. Assign a root spin to zero. Integrate the horizontal bits along row zero. Its winding check makes the last edge return consistently to the root. In each column, integrate upward from its spin on row zero. The XOR of all face equations between neighboring columns gives equality of the vertical winding parities in those columns, since all intermediate horizontal terms cancel. The vertical winding check then ensures all wraparound vertical edges agree. At each row a square face equation carries the horizontal consistency from one row to the next, so every horizontal edge agrees.

For a triangular grid, each square has a common diagonal and two triangle checks. XOR of the two checks gives its square check. Either individual triangle equation then fixes the diagonal from the other two edge labels. The same construction gives a lift.

To handle nonzero winding values, XOR the corresponding seam cuts into the labels. Each seam cut has even XOR on all faces and flips exactly one winding value. The adjusted labels satisfy the preceding lifting proof. This also establishes that all four sectors exist and differ only by such cuts, up to an ordinary spin assignment.

There is also a rank check. A collection of face equations sums to zero exactly when both faces incident to each edge are either selected together or absent together. The face adjacency graph is connected, so the only nonempty dependence is the sum of all faces. The space of locally valid edge labels has dimension \(|E|-|F|+1=|V|+1\) by the torus Euler identity. Labels coming from spins have dimension \(|V|-1\), because a global spin flip changes no differences. The quotient has dimension two, matching the explicit winding checks.

## Exact transfer and the role of a closing twist

An integer pair cost is \(c_e(d)\) for edge difference \(d\in\{0,1\}\). At width \(W\), a column state is a vector \(s\in\{0,1\}^W\). Let \(V_j(s)\) be the sum of vertical costs in column \(j\), including vertical seam twist \(b\). Let \(H_j(s,t)\) charge the horizontal and optional diagonal edges joining column \(j\) to the next. A diagonal at the vertical seam also sees \(b\). The transition energy is

\[
M_j(s,t)=V_j(s)+H_j(s,t).
\]

Transitions are composed using addition in a path and minimum over intermediate states. The closing sector imposes \(s_L=s_0\oplus a\mathbf1\). The last horizontal and diagonal edges use that closing state, which supplies the horizontal seam bit \(a\).

The same matrices define a defect generating function when each entry is replaced by \(z^{M_j(s,t)}\). The closing condition \(s_L=s_0\oplus a\mathbf1\) then sums the corresponding matrix elements of the ordinary product. If any costs are negative, extracting an appropriate constant energy shift gives an ordinary polynomial. The min-plus version computes its least occupied exponent directly, using signed integer costs and keeping a minimizing witness. The holomorphic form can use that seam operator even when the local transfer matrix itself is unchanged.

The implementation fixes the first column, runs the transfer, minimizes over its possible states and checks the lifted edge labels independently. Global spin-flip symmetry permits pinning one bit of the first column. For length \(L\) the implementation uses \(O(LW4^W+L8^W)\) arithmetic operations over integers with polynomial bit length, and \(O(L4^W)\) stored entries. Width, rather than length, governs this bound. The experiment gives an exact family with fixed-width periodic boundaries. A separate bounded-genus method would be needed to remove this width dependence.

Each signed NAE factor on a geometric triangular face contributes one equal literal pair when satisfied and three when violated. The solver adds these pair contributions to the same integer objective. The \(00\) result includes a Boolean witness and the exact number of violated factors. Twisted solutions on a triangular face have well-defined local literal values because the twist bits have zero XOR around that face.

## A weighted seam can move

Choose preferred seam charges \((p_x,p_y)\). Let a horizontal edge weight depend only on its column, with one cheapest column of weight \(w_x\). Let a vertical edge weight depend only on its row, with cheapest row of weight \(w_y\).

If the requested horizontal winding differs from \(p_x\), all \(W\) disjoint horizontal loops need at least one deviation each. This costs at least \(Ww_x\). A single full cut in the cheapest column attains it. The corresponding vertical bound is \(Lw_y\), attained by a full horizontal cut. These lower bounds charge disjoint sets of edges. The two cuts preserve even face parities when combined. Thus the exact optimum is

\[
Ww_x(a\oplus p_x)+Lw_y(b\oplus p_y).
\]

The \(63\times5\) weighted control uses \(w_x=2,w_y=3\), both at positions away from the preferred seams. Its periodic optimum is 199. The displayed repair can move without changing the winding information. A separate gauge experiment changes the spin reference at a seeded set of vertices, swapping each pair cost when its endpoints have different gauge bits. All four minima and the complete face and winding summaries are preserved, by the bijection that XORs the gauge into each witness.

## Replay

Run `python3 -B run_torus.py --verify` to compare with [torus_results.json](torus_results.json). The standard library suffices. The replay includes the two large weighted controls, four \(9\times5\) examples with witness and repair coordinates, and a 65-variable pair of triangular NAE examples with exactly zero and one optimal violations. Small verification includes 192 sector optima checked by truth tables and 2,048 lifted edge labelings checked against both local and winding conditions. The large grid optima follow from the disjoint-loop lower bounds and their matching cut certificates.
