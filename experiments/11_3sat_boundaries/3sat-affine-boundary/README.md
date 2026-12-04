# Which part of a 3SAT boundary survives a spectral projection?

Fang & Fox Lemma Office · Black Swan methods experiment

Two strict 3-CNF formulas on six variables have the identical signed-incidence Gram matrix \(8I_6\). One has eight satisfying assignments. The other has zero. The missing datum is the parity of the three signs at a vertex. Keeping those joint signs gives an exact counting algorithm on formulas with a small residual rank.

The input instances, solver, audit and exact counts are included here. The [Beal companion experiment](../beal-flowers/05_transport_pullback/README.md) tests the corresponding question of what survives a geometric transformation. Their obstructions and proofs are independent.

## A tetrahedron with opposite answers

Put one Boolean variable on each edge of a tetrahedron. At each vertex v require that its three incident edge bits sum to a specified charge b(v) modulo two. Encode this constraint as the four clauses that each forbid one triple of the wrong parity. A clause uses three distinct variables. Four vertices give 16 clauses.

Let L be the real clause-by-variable matrix. Its entries are +1 for a positive literal, −1 for a negative literal and zero for absence. In each four-clause block each used column has squared norm four. The pairwise products of any two used columns sum to zero, for either choice of charge. Each edge belongs to two blocks. Hence

\[
L^{\mathsf T} L=8I_6
\]

for all 16 charge vectors. The two matrices have the same singular values, and any statistic determined by this Gram matrix is identical.

Adding the four *parity equations* instead counts every edge twice. Their right sides must sum to zero. An odd total gives an explicitly checkable contradiction, \(0=1\) over the two-element field. With even charge, assign the three edges off a spanning tree arbitrarily. Successively solve leaf equations for the tree edges. The last equation holds by evenness, yielding exactly eight solutions. These are classical Tseitin graph formulas. The test here applies our spectral proposal to them. [Tseitin formulas and the even-charge condition](https://www.cs.toronto.edu/~toni/Papers/kfoldtseitin.pdf)

![Tetrahedral parity formulas with eight and zero models](tetrahedron_control.png)

## Proof angle for a mixed formula

Given an ordinary strict 3-CNF, look for complete four-clause parity blocks on each variable triple. A partial block stays in the ordinary formula. Duplicate copies are immaterial for satisfiability and model counts. If both parities occur on one triple, both equations are recovered and elimination detects a contradiction. This extraction pattern has established precedents. [Nawrocki et al., XOR Local Search, section 3](https://cca.informatik.uni-freiburg.de/papers/NawrockiLiuFroehlichHeuleBiere-SAT21.pdf)

Write the result as a linear system \(Ax=b\) over \(\mathbb F_2\) and residual clauses H. Record row operations. An inconsistent system returns source equations whose sum is \(0=1\). Otherwise Gaussian elimination gives a point \(x_0\) and kernel \(K\) of dimension k. Let S contain exactly the variables mentioned by H, and let \(r=\dim \pi_S(K)\), the rank of the coordinate projection of the kernel onto S.

**Counting lemma.** For every residual assignment \(s\) in \(\pi_S(x_0+K)\), exactly \(2^{k-r}\) core solutions restrict to s. Subtract one lift of s. This identifies all other lifts with the kernel of the restricted projection, of dimension \(k-r\). All residual clauses read only s. Therefore

\[
\#F=2^{k-r}\sum_{s\in\pi_S(x_0+K)}[H(s)].
\]

The solver selects lifted kernel directions whose projections form a basis. Walking their Gray code visits the representatives exactly once and recovers a full witness as soon as one passes H. It costs polynomial preprocessing and \(2^r\) times polynomial work, counting integer bit lengths. In particular, the method is polynomial on families where this computed r is at most a fixed constant times the log of the input size. Computing the kernel basis is polynomial even when r is large.

This extends Black Swan's labelled frontier idea to a particular class of algebraic interiors. Equal boundary labels really are interchangeable for every continuation that reads those variables. Rank says how many labels can occur after the parity constraints. For an unrestricted residual formula its rank can grow linearly. For k disjoint positive 3-clauses the code sees r = 3k, even though the independent-factor count is simply \(7^k\). This measures a limitation of this algorithm. The implementation returns UNKNOWN when its enumeration cap is exceeded. [Fang & Fox IDEAS, sections 16–21](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/18a61c285bfc5edb6f37dcff91663062e5708bd4/IDEAS.md)

## A connected instance with eight representatives

Take the prism graph on two 40-cycles. Its 120 edge variables and 80 even vertex equations give kernel dimension \(120-80+1=41\). Add one ordinary clause requiring at least one of three selected consecutive rung variables to be true. Every pattern on those three extends. For each selected rung take the cycle going out along that rung and back along a fourth, unselected rung using paths in the upper and lower rings. The three cycle vectors project onto the three coordinate vectors. Thus r = 3 and precisely seven of the eight representatives pass. The answer is exactly \(7\cdot2^{38}=1,924,145,348,608\). The saved witness is checked against the original 321 clauses.

| Exact check | Coverage |
|---|---:|
| Every subset of the eight clauses on one triple | 256 formulas |
| Seeded mixtures of ordinary clauses and parity blocks, 4–10 variables | 160 formulas |
| Every charge vector on the tetrahedron | 16 formulas |
| Total comparisons to a separate exhaustive truth-table evaluator | 432 |
| Connected prism count | Independent spanning-tree and cycle-space calculation |

The rank cap also has an explicit failure control for the joint enumerator. These are counts and constructive identities. No running-time claim for unrestricted 3SAT follows.

## Reproduce and build on it

Run `python3 run_experiments.py` in this folder. Python's standard library suffices. It writes [the exact results](sat_results.json) and four DIMACS inputs. Inspect the [even tetrahedron](tetrahedron_even.cnf), [odd tetrahedron](tetrahedron_odd.cnf), [connected prism](prism_mixed.cnf), or [correlated residual clauses](correlated.cnf). Try `python3 affine_sat.py prism_mixed.cnf --rank-limit 3` or `python3 affine_sat.py correlated.cnf`. The standard DIMACS input must have three distinct variables per clause. The printed witness encodes variable i in bit i−1. The Python entry points are `count_models` for the joint enumeration and `count_by_components` for the rank-tested product. [Source](affine_sat.py)

## When two residual pieces can be counted separately

Partition the residual clauses into components by shared variables. Let their disjoint scopes be \(S_i\), with projected kernel ranks \(r_i\). The joint image is a subspace of the product of the component images. It equals that product exactly when \(r=\sum_i r_i\), by equality of dimensions. Translating by the particular solution gives the same result for the affine images. In that case the count is \(2^{k-r}\prod_i h_i\), where \(h_i\) is the number of locally satisfying projected assignments. The component enumerator costs \(\sum_i 2^{r_i}\) times a polynomial, with a global linear solve to assemble a witness. If ranks fail to add, the code reverts to the joint calculation. This is a sufficient and necessary test for independence of *all* projected labels. A particular pair of clause predicates might still factor accidentally.

For twelve disjoint clauses on 36 variables, the joint algorithm returns UNKNOWN at its test cap. The component algorithm examines 96 local representatives and counts \(7^{12}=13,841,287,201\) assignments. An eight-variable control has disjoint residual clauses with ranks 3 and 3, linked by the parity core forcing their first variables equal. Their joint rank is 5. Treating them as independent predicts 49 assignments. The exact answer is 48. Both counting algorithms agree with the same 432 truth tables, and this additional correlated case is separately checked by brute force.

The proof question for larger jewels is how to choose a decomposition with small certified ranks at each stage. These examples establish the factorization test for a supplied partition. They provide no uniform width or rank bound.
