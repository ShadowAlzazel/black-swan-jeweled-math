# Pair signed tile defects in the planar dual

A signed not-all-equal triple has one equal pair of literal values when it is satisfied and three when it is violated. Summing these equal-pair penalties over \(m\) triples gives

\[
P(x)=m+2\,\#\{\text{violated triples under }x\}.
\]

For a pair of variable names \(u,v\), write \(y_{uv}=x_u\oplus x_v\). Each occurrence of the pair contributes its penalty to one of the two possible values of \(y_{uv}\), determined by the two literal signs. Add all pair occurrences before measuring the graph. Pairs whose two costs agree contribute a constant. For the other pairs, keep the preferred difference \(p_e\) and the positive excess cost \(w_e\) of choosing the other difference.

This gives a constant \(C\) and the exact objective

\[
P(x)=C+\sum_e w_e[z_e=1],\qquad
z_e=y_e\oplus p_e.
\]

The active pair graph is tested for planarity after this aggregation. Variable identifiers that dropped out of the graph still appear in the returned witness. They can take arbitrary values.

## Plane faces encode all the cycle equations

An edge assignment arises from vertex bits if and only if its XOR on every cycle is zero. Necessity follows by canceling each vertex bit twice. For sufficiency, set one root per component to zero and integrate the edge differences along a spanning tree. The cycle equations guarantee consistency at the remaining edges.

In every connected plane component, its facial boundary walks span the graph's binary cycle space. This includes the exterior face. A bridge occurs twice in a single facial walk and has no effect on that face's XOR. Define a face to be odd when the preferred differences have XOR one on its walk. Repaired edge values lift exactly when the dual edges crossing the repaired primal edges have odd degree at these odd faces and even degree everywhere else. A set with these degree parities is called a \(T\)-join, where \(T\) is the set of odd faces. There are an even number of odd faces in each connected component. [Barahona, *On the computational complexity of Ising spin glass models*, `3.2](https://doi.org/10.1088/0305-4470/15/10/028)

## Shortest paths and exact matching

Use the repair cost \(w_e\) on the corresponding dual edge. Compute shortest paths between all pairs of odd faces within each component, then find a minimum-weight perfect matching on that distance graph. XOR the edges along the matched paths to recover a \(T\)-join. All distances and matching weights are integers.

For optimality, any \(T\)-join can be decomposed into trails pairing odd vertices and closed trails. Its cost bounds the minimum matching cost from above. Conversely the XOR of shortest matched paths is a valid \(T\)-join whose cost is at most the matching cost. Thus both minima agree and the lifted assignment attains the exact optimum. This also explains why the code checks that its repair cost equals the matching cost, even when building the repaired edge set by symmetric difference.

The implementation handles separate plane components independently. A dual loop across a primal bridge needs no repair, since no cycle uses that bridge. Parallel dual edges are kept with their individual costs so the path can identify the original edge to repair.

## Solver entry points

`solve_nae(factors)` accepts signed triples of distinct variables. It returns the optimum number of violated factors, exact SAT or UNSAT status, and a lifted maximizing witness when the active graph is planar. For a nonplanar active support it returns `NONPLANAR` with the surviving pairs and costs.

`solve_pairs(costs, constant=0, variables=())` minimizes an integer weighted objective indexed by pair differences. Each pair `(u, v)` maps to `(cost_equal, cost_different)`. The function accepts signed costs and can preserve extra variables through `variables`. It returns `OPTIMAL` or `NONPLANAR`. Output includes the facial walks of the combinatorial embedding, odd face identifiers, matched dual paths, repaired primal edges and a checked witness. The embedding may differ from a supplied drawing if the graph admits different cyclic orders.

Both solvers rely on NetworkX for the planarity embedding and blossom matching. Shortest paths, aggregation, and lifting operate directly on exact integers. The procedure has polynomial cost in the encoded instance size. Its condition is planarity of the surviving pair graph after the algebraic cancellations.
