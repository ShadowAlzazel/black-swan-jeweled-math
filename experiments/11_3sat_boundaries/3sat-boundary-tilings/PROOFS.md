# Exact boundary relations and existential projections

## 1. What counts as the same state?

Fix a variable partition \(S,T\) in a Boolean formula \(F\). Write \(M[p,t]=F(p,t)\) for the zero-one matrix of whole assignments. If a label for \(p\) must answer all later choices of \(t\), two prefixes can share a label exactly when their rows coincide. The number of distinct nonzero rows is the minimum number of live labels. One shared reject terminal suffices for the zero row. This is the residual-function interpretation of a fixed-order decision diagram. Each cut can be considered separately for a lower bound.

An exact linear contraction through a single interface of dimension \(d\) has \(M=UV\) and hence \(\operatorname{rank}M\le d\). This statement allows complex coefficients and arbitrary invertible linear changes of basis on either side. It concerns representations of the entire two-sided function. A SAT decision procedure may instead compute \(G(t)=\bigvee_p M[p,t]\). This one function expresses all possible futures at once and can discard the identities and multiplicities of past assignments. The two size measures need separate analysis.

## 2. The grid and the golden ratio

For a simple graph \(G\), use one variable \(x_v\) per vertex and a clause \(x_u\lor x_v\) per edge. The zero vertices form an independent set. To produce strict 3SAT, replace each edge clause \(D\) by \((D\lor g_e)\land(D\lor\neg g_e)\) with one private guard per edge. This equals \(D\) for each value of \(g_e\). The number of guard extensions is irrelevant to decision. Restricting every guard to a fixed value recovers the graph function, so lower bounds for the visible bits apply with guards placed anywhere in an order or tree. The padding has linear size in the number of edges.

For a cut \(S,T\), the zero set \(I\) of a valid past is independent in \(G[S]\). Its constraints on the future require the vertices of \(N(I)\cap T\) to be one, in addition to the fixed edges internal to \(T\). Every such set of forced vertices gives a distinct residual function. If two sets differ at \(v\), set just \(v\) to zero on the future side. This tests the difference while satisfying every internal future edge. Consequently the exact live width at this cut is

\[
q(S)=\big|\{N(I)\cap T:\ I\subseteq S,\ I\text{ independent}\}\big|.
\]

This identity also gives a small-instance audit over every order. Initialize \(B(\varnothing)=1\), then use

\[
B(S)=\max\!\left(q(S),\min_{v\in S} B(S\setminus\{v\})\right).
\]

The last processed vertex in \(S\) must be one of its members. Conversely appending it to the best predecessor realizes the candidate peak. The computation is exponential and serves only as an oracle for small examples.

At a straight vertical cut of height \(h\), \(I\) on the last past column can be any subset of nonconsecutive rows. All other past vertices may be one. Its facing neighbors are exactly the forced future bits. The family \(\mathcal I_h\) of such row masks satisfies \(a_0=1,a_1=2,a_h=a_{h-1}+a_{h-2}\), by including or excluding the last row. Thus \(q=F_{h+2}\), growing as \(\varphi^h\) up to a constant factor.

For an exact rank computation, set all vertices except the two facing columns to one. On independent masks \(I,J\in\mathcal I_h\), the cut matrix restricts to \(D_{I,J}=[I\cap J=\varnothing]\). Put \(Z_{I,K}=[K\subseteq I]\). The family is closed under subsets, so inclusion–exclusion gives

\[
D=Z\,\operatorname{diag}((-1)^{|K|})\,Z^{\mathsf T}.
\]

Ordering masks by size makes \(Z\) triangular with unit diagonal. The determinant of \(D\) is therefore \(+1\) or \(-1\). This supplies rank \(F_{h+2}\) over every field. The number of distinct nonzero rows of the full cut gives the matching upper bound.

## 3. Moving the seam or splitting it into a tree

Take \(h\ge2\) and consider any cut with both sides containing at least \(h^2/3\) of the original \(h\times h\) grid vertices. If at least \(h/3\) rows contain both colors, each supplies a crossing edge. Otherwise the mixed rows cannot contain a full third of the vertices. Both colors must then have a monochromatic row, and every column crosses between them. There are at least \(h/3\) crossing edges in either case.

In any graph of maximum degree \(\Delta\), greedily choose a crossing edge and discard every crossing edge with an endpoint equal or adjacent to an endpoint of that edge. The closed neighborhoods of its endpoints together contain at most \(2\Delta\) vertices, incident to at most \(2\Delta^2\) edges. The chosen crossing edges form an induced matching of size \(m\ge |E_{\rm cut}|/(2\Delta^2)\). Fix every vertex outside the matching to one. What remains on the cut is the tensor product of \(m\) single-edge relations,

\[
\begin{pmatrix}0&1\\1&1\end{pmatrix}^{\otimes m}.
\]

Its rank is \(2^m\) over every field. Each row is live and distinct. The grid has \(\Delta=4\), hence at least \(2^{h/96}\) labels and linear interface dimension at a balanced cut. This deliberately loose lower bound is superpolynomial in the bit length of the padded grid family, \(O(h^2\log h)\).

Every fixed variable order reaches such a cut. For a binary decomposition tree, delete guard leaves and suppress unary nodes. Starting at the root, descend to a child of weight greater than \(2h^2/3\) as long as there is one, with weight counted in grid leaves. At the stopping node the heavier child has weight between \(h^2/3\) and \(2h^2/3\). This cut lifts back to an original tree edge. The conclusion applies to a single label table or linear interface carrying the whole relation at that edge. A network with multiple crossing indices is charged their product dimension for this argument.

On a fixed-degree expander family, every balanced cut has linearly many crossing edges. The same matching proof gives \(2^{\Omega(n)}\) for \(n\) graph vertices, with linearly many padded variables and clauses. Uniform bit encodings of the vertex names cost \(O(\log n)\) bits each. The graph-CNF ordered-decision-diagram lower bound is classical. The grid proof and its straight-seam determinant specialize it in terms of the proposed tiling experiment. [Bova and Slivovsky](https://doi.org/10.1007/s00224-016-9715-z)

## 4. Exact symbolic decision and its polynomial bound

Let all clauses involving \(x\) be \(x\lor A_i\) and \(\neg x\lor B_j\). Keep all other clauses and replace these by the nontautological \(A_i\lor B_j\). For any assignment to the other variables, an extension fails exactly when some \(A_i\) and some \(B_j\) are both false. Thus this elimination computes \(\exists x\,F\) pointwise. It also gives witness reconstruction. In reverse elimination order set \(x\) true if any positive tail \(A_i\) is false, and false otherwise.

With binary inputs, each tail contains at most one literal. Every output remains binary, unit, or empty. After deduplication, the total number of possible clauses on \(q\) variables is \(1+2q+4\binom q2=2q^2+1\). There are at most \(2q-1\) parents of each polarity involving a given variable. Over \(n\) eliminations this gives \(O(n^3)\) candidate resolution pairs plus polynomial indexing, witness and input-processing costs. The bound applies to arbitrary signs and arbitrary variable orders. [Eén and Biere](https://cca.informatik.uni-freiburg.de/papers/EenBiere-SAT05.pdf)

For strict triples, our preprocessing adds each binary clause implied by a complementary pair and removes only clauses subsumed by known shorter clauses. This preserves the entire Boolean function. Let \(b\) be a supplied search budget for hitting all remaining ternary scopes. Branch on the three variables of an uncovered scope. A hitting set extending the current choice must contain one of them. The search has depth at most \(b\), with a polynomial disjoint-scope packing check that can stop a branch early. Finding one set costs \(O(3^b\operatorname{poly}(L))\). Trying the assignments of the found set adds \(O(2^b\operatorname{poly}(L))\). Setting \(b=\lfloor c\log_2 L\rfloor\) gives a polynomial-time procedure that decides every formula in the promised class and may return UNKNOWN outside it. The constant \(c\) is fixed across inputs. The search tree bounds the cost of finding the hit set as well as certifying it.

For the chain of length \(n\) forbidding each homogeneous triple, no complementary pair folds. The disjoint triples starting at \(1,4,7,\ldots\) force at least \(\lfloor n/3\rfloor\) hits. Positions \(3,6,9,\ldots\) attain the bound. The four-state chain sweep therefore succeeds on a family where the binary backdoor parameter is linear. This is a limitation of this parameter and leaves other orders and algorithms available.

## 5. Affine constraints at the boundary

Encode a three-bit even-parity equation by the four strict clauses excluding its wrong assignments. A chain of \(m-2\) such equations computes the even parity of \(m\ge3\) visible bits using \(m-3\) private prefix-sum bits. Each accepted visible assignment has one extension. After projecting out the private bits the result is the even-parity function. Every nontautological clause implied by this function mentions all \(m\) variables. Otherwise falsify all of its literals and use a missing variable to make parity even. A full-width clause forbids only one odd assignment, so an equivalent CNF using only the visible variables needs at least \(2^{m-1}\) clauses. The clauses excluding each odd assignment attain equality. Retaining an affine row or keeping auxiliary variables avoids this particular output requirement.

Finally, for an original clause with literals \(a,b,c\), introduce fresh \(p,q,r\), require \(p\oplus q\oplus r=1\), and impose the three binary implications \(p\Rightarrow a,\ q\Rightarrow b,\ r\Rightarrow c\). A satisfying input with \(t>0\) true literals has \(2^{t-1}\) valid selector choices, namely the odd subsets of its true positions. An all-false input has none. Different clauses have private selectors, so conjunction preserves feasibility in both directions. For \(m\) clauses the construction uses \(3m\) auxiliary variables, \(m\) disjoint parity rows and \(3m\) binary clauses. The undirected graph of binary clauses is a disjoint union of stars centered on the original variables. The transformation preserves feasibility. The exact multiplicities explain why it generally changes model counts. Every strict 3SAT instance occurs in this class. This puts the remaining worst-case question at the interaction between the two representations.
