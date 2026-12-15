# Finding a repair tree from its columns

The input is a binary support matrix \(A=(a_1,\ldots,a_m)\), a target \(b\), and nonnegative integer costs \(c_j\). A feasible repair selects columns whose XOR is \(b\) and has cost equal to the sum of their costs. Zero columns can be omitted. Among identical nonzero columns, the cheapest representative suffices. An even number of copies contributes zero and can be removed. An odd number can be replaced by the cheapest copy.

## What a cut must remember

Let \(H\) be the columns handled by a tree and let \(C\) be a linear projection of check syndromes. In the matching route, \(H\) contains the columns supported on at least three checks. The remaining columns make a graph whose vertices are check labels. One-check columns are edges to a dummy vertex. \(C\) takes the XOR of actual check charges in each connected component that excludes the dummy. The image of the deferred graph columns is exactly \(\ker C\). All graph edges preserve these parities. Conversely an even demand in a component can be paired by paths in any spanning tree. The dummy can absorb either parity in its own component. The implementation uses Gaussian elimination to represent the same quotient, since a syndrome reduces to zero exactly when it lies in the deferred graph span. The matching cost depends on the full residual syndrome. [Matching and repair theory](../3sat-transformation-audit/REPAIR_THEORY.md)

In the route that puts every repair in the tree, \(H=A\) and \(C\) is the identity. This needs no graph completion. The goal in either route is to process only subtree syndromes that can still be completed in the projection.

For a node with leaf set \(S\), let \(U_S=\operatorname{span}\{a_i:i\in S\}\), let \(\bar S\) be its complement in \(H\), and write \(U=U_S+U_{\bar S}\). First check that \(Cb\) lies in \(CU\). The admissible full syndromes at \(S\) are

\[
E_S=\{s\in U_S: C(b+s)\in CU_{\bar S}\}.
\]

Because the target is feasible in the projection, \(E_S\) is a nonempty affine fiber of the linear map from \(U_S\) into \(CU/CU_{\bar S}\). The map is onto because \(CU=CU_S+CU_{\bar S}\). Its rank is \(\dim CU-\dim CU_{\bar S}\), so

\[
d(S)=\log_2 |E_S|
     =\dim U_S-\dim CU+\dim CU_{\bar S}.
\]

An equivalent expression makes the two contributions visible.

\[
d(S)=\dim(U_S\cap\ker C)+\dim(CU_S\cap CU_{\bar S}).
\]

The last term is the connectivity of the projected column matroid across the cut, using the rank-intersection convention. The first term counts differences between full syndromes that are invisible to the projection. Two such syndromes can have different completion costs in the ordinary graph, so projected labels alone are insufficient in the matching route.

At the root \(q=\dim U-\dim CU\). The matching route retains \(2^q\) candidates at that point. This is an exact count for these tables, even if a different solver could avoid enumerating them. Moving the ordinary columns into the tree gives \(C=I\) and \(q=0\), while changing the projected cut problem.

## Why the tree dynamic program is exact

For each full label in \(E_S\), store the cheapest selection realizing it in the subtree. At a leaf, the possibilities are taking or skipping its column. At an internal node, combine child labels by XOR and add costs. A child of a feasible parent label cannot have failed its own projected completion test, because the sibling together with the external complement supplies the needed projected syndrome. Thus pruning preserves every choice that could participate in a feasible repair. Keeping only the cheapest selection for each full label is sound because all future feasibility and graph costs use that label. Keep predecessor selections to reconstruct a witness.

The root either reads the required syndrome in the all-column route or tries exact graph completion against each full residual syndrome in the matching route. Both lead to the same mathematical optimum. The implementation chooses the smaller peak width, breaking ties by the predicted total of join combinations and root candidates. These quantities are available before expanding any table. On a verified tree of maximum dimension \(d\), each join takes at most \(2^{2d}\) pair combinations. There are fewer than \(2m\) nodes. Thus the solving phase takes \(O(m\,2^{2d}\operatorname{poly}(L))\) bit operations for input length \(L\), including polynomial matching costs at the root and rank checks. The task of finding the tree has its own bound. A measured \(d=O(\log L)\) gives polynomial work for the resulting instance when discovery is polynomial.

## Recovering independent blocks without group labels

Gaussian elimination on the **projected** columns supplies a basis \(B\). For every nonbasis column \(p_j\), express \(p_j\) as an XOR of the unique subset of \(B\) that represents it. Join column \(j\) to those basis columns. A zero projected column has empty representation and is an isolated loop in this construction.

Each nontrivial fundamental circuit lies entirely in one resulting component. These circuits generate all binary dependencies, since in any relation the nonbasis columns can be removed one by one by adding their fundamental circuits. The remaining relation among basis columns is zero. Hence a relation splits into relations inside the components. Their projected spans form a direct sum. Conversely, any circuit meeting more than one component would give a relation containing a proper dependent subset from one of them, contradicting circuit minimality. Thus this procedure gives exactly the connected components of the projected matroid, regardless of the chosen basis.

This step needs neither supports that look separate in the original matrix nor labels from a generating construction. A cut between unions of recovered components has zero projected overlap. The matching route can still couple those components through full syndromes. A connected projected component may require further choices about its internal tree.

## A connected example where deferring matching is costly

For each group \(i\), take six private checks \(a,b,c,d,e,f\). Let its first two columns be \(A_i=\{a,b,c,d\}\) and \(B_i=\{c,d,e,f\}\). Introduce two core checks \(u_i,v_i\) with an ordinary column \(N_i=\{u_i,v_i\}\). The third large column is \(D_i=A_i+B_i+N_i\), where addition is XOR. For every consecutive pair of groups add an ordinary bridge \(\{v_i,u_{i+1}\}\). The full input incidence is connected.

With matching deferred, all core checks form one ordinary component. Each \(N_i\) is invisible to its charge, so the projected large columns are \(A_i,B_i,A_i+B_i\). With \(g\) groups, the large columns have full rank \(3g\) and projected rank \(2g\). Thus this route has root dimension \(g\), even with a perfect internal tree.

With every column in the tree, each block \(\{A_i,B_i,D_i,N_i\}\) is a four-column circuit. No dependency can use a bridge, since parity across the core checks in groups \(1,\ldots,i\) is nonzero on the \(i\)-th bridge and zero on every other column. After deleting bridges, each block has disjoint checks, so the full matroid splits into these four-column circuits and singleton bridges. The discovery step recovers the blocks from the shuffled matrix. Keep each block together in the tree. A proper cut inside a circuit has intersection dimension one, and cuts between components have dimension zero. Thus this route can run with at most two live states.

For target \(\sum_i(A_i+B_i)\), the same bridge parity check forces every bridge to be absent in every feasible repair. Within a block the choices are picking \((A_i,B_i)\) or picking \((D_i,N_i)\). The sum of their cheaper costs is an independent certificate for the tested optimum.

## A family where every tree in the two routes is wide

Take the edge-incidence matrix of the complete graph \(K_n\), for \(n\ge 3\), with each check row duplicated. Every column now has four checks. Both routes therefore put every column in the tree with identity projection. Duplicating rows preserves every column rank.

Write \(M=\binom n2\) for the number of columns. Every full binary leaf tree on \(M\) leaves has a cut with at least \(\lceil M/3\rceil\) leaves on each side. To find one, start at the root and descend into a largest child while the current subtree has more than \(2M/3\) leaves. The first subtree under this threshold still has at least \(M/3\) leaves.

For a side with binary incidence rank \(r\), let the graph components on that side have sizes \(t_1,\ldots,t_k\), including isolated vertices. Its rank is \(\sum_i(t_i-1)\), since the edges of a spanning tree in each component give a basis. Its edge count is at most \(\sum_i\binom{t_i}{2}\le\binom{r+1}{2}\). The latter inequality follows by putting all of the nonnegative integers \(t_i-1\) into one summand of the convex function \(x(x+1)/2\). Set \(s=\lceil M/3\rceil\). At the balanced cut, each side has rank at least \((\sqrt{1+8s}-1)/2\). The full rank is \(n-1\), so the cut dimension is at least

\[
\sqrt{1+8s}-n=\left(\frac{2}{\sqrt{3}}-1\right)n+O(1).
\]

The zero target is feasible, so on this target the uncapped table algorithm encounters \(2^{\Omega(n)}\) live labels on every such tree. The same bound holds for any feasible target. This gives a superpolynomial lower bound in the encoded input length for the explicit state tables, even with an optimal tree. A cap can return an unresolved result before allocating those tables. Yet the instances are easy after removing one of each pair of identical check rows. For a feasible target the paired check values agree, and row deduplication restores the ordinary graph matching problem. The example isolates a limitation of the current coordinate choice and shows why discovering useful check coordinates can matter even after exact width optimization.

## Scope and prior work

Trellises and tree realizations of linear codes already use rank to describe how information crosses a cut. Kashyap relates code tree state complexity to matroid branchwidth. Hliněný and Oum give a fixed-parameter algorithm for finding a branch decomposition of a matroid represented over a fixed finite field. This experiment uses the projected components and directly measured cut dimensions to compare retaining graph repair at the root with moving those columns into the tree. [Kashyap, *On Minimal Tree Realizations of Linear Codes*](https://arxiv.org/abs/0711.1383) · [Hliněný and Oum, *Finding Branch-Decompositions and Rank-Decompositions*](https://doi.org/10.1137/070685920)

These proofs account for the size of the exact syndrome tables on a specified tree. A cap on that size can leave a feasible instance unresolved. Exponential table sizes establish a limit for this representation. The missing general result is a guaranteed polynomial-cost way to obtain a tractable representation for every strict 3SAT input.
