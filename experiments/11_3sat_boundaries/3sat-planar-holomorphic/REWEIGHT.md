# Positive reweighting to planar pair interactions

A clause can be assigned any strictly positive rational penalty for violation. The sum of penalties is zero exactly on the satisfying assignments. This permits changes in the algebra of the objective while preserving the SAT decision. The experiment asks which changes can remove all cubic interactions and confine the remaining pair interactions to a proposed planar graph.

## The exact objective

Use Boolean bits \(x_v\in\{0,1\}\), spins \(S_v=(-1)^{x_v}\), and literal signs \(s_{iv}=1\) for a positive literal or \(-1\) for a negative literal in clause \(i\). A clause on a set \(C_i\) of three distinct variables has the violation indicator

\[
I_i(S)=\frac18\prod_{v\in C_i}(1+s_{iv}S_v).
\]

For strictly positive weights \(w_i\), consider the scaled polynomial

\[
P(S)=8\sum_iw_i I_i(S).
\]

Its coefficient on the monomial indexed by a subset \(D\) of size one, two, or three is

\[
\sum_{i:D\subseteq C_i}w_i\prod_{v\in D}s_{iv}.
\]

The target graph lists allowed pairs of original variables and allowed edges from original variables to a shared anchor \(a\). Require every cubic coefficient to vanish. Require a quadratic coefficient to vanish if its pair is absent from the target graph. Require a unary coefficient on \(v\) to vanish if \((v,a)\) is absent. Each requirement is a homogeneous linear equation in the clause weights. Any strictly positive rational solution can be rescaled so that its smallest weight is at least one.

The code first verifies unit weights. For nonuniform weights it minimizes their sum on \(Aw=0,\ w_i\ge 1\) using a sparse numerical linear program. Numerical candidates are rationalized and checked against every equation using exact fractions. If rationalization fails, the search returns UNKNOWN. A nonempty cancellation row with all terms of the same sign gives an exact obstruction for the specified graph. The search reports IMPOSSIBLE for this case and records the monomial, sign and contributing clause indices. Graph selection and more general infeasibility certificates are outside this search routine.

## Anchor and witness transport

Write each original spin as \(S_v=T_vT_a\) with lifted spins \(T_v=(-1)^{z_v}\). A unary term becomes an edge term between \(v\) and \(a\), and a quadratic term becomes \(T_uT_v\), since \(T_a^2=1\). The original bit is therefore

\[
x_v=z_v\oplus z_a.
\]

This works for both anchor values. After multiplying by a common denominator, all surviving coefficients and the constant are integers. A pair term with coefficient \(c\) has value \(c\) when the lifted bits agree and \(-c\) otherwise. To make the stored edge costs nonnegative, add \(|c|\) to its two values and subtract that amount from the objective constant. The complete pair objective is exactly \(8D\sum_iw_iI_i(S)\), where \(D\) is the least common denominator. A minimum of zero yields a checked satisfying assignment. A strictly positive minimum from the exact matching solver proves UNSAT. An isolated anchor may be assigned either bit.

## A case that needs nonuniform weights

Take the signed clauses

\[
(x_1\lor x_2\lor x_3),\quad
(\neg x_1\lor x_2\lor x_3),\quad
(x_1\lor\neg x_2\lor\neg x_3).
\]

Permit the three variable pairs and the anchor edges at variables two and three. The resulting target graph is \(K_4\) with one edge removed. Unit weights leave a nonzero coefficient on both \(S_1S_2S_3\) and \(S_1\). The weights \((1,2,1)\) cancel both terms. There are five satisfying source assignments, and all 16 lifted assignments agree with the compiled objective. The fractional weights \((1/3,2/3,1/3)\) give the same integer objective when the denominator is included.

A single clause on a given triple supplies a nonzero cubic term that cannot be canceled by a positive weight in the original coordinates. At the other extreme, taking all eight sign patterns on one triple gives a constant violation penalty, because exactly one clause fails at every source assignment. These controls distinguish a failure to find a planar objective from a valid positive minimum.

There is an exact criterion for canceling just the cubic terms. On every occurring triple, the products of the three literal signs must include both \(+1\) and \(-1\). If there are \(p\) clauses of the first sign and \(q\) of the second sign, give the first group weight \(q\) and the second group weight \(p\). This cancels its cubic coefficient independently of the other triples. The additional unary and pair cancellations link different triples. Finding a planar support must account for those links.

Run `python3 -B run_reweight.py --verify` with SciPy installed. The audit covers all 255 nonempty subsets of signed clauses on one triple under two proposed supports. Its 324 certified compilations agree with 5,184 explicit lifted-assignment evaluations. The single-clause obstruction, fractional weights, and an isolated anchor with a sparse label are checked separately.

The successful cases expose exact pair structure. The general question remains whether every input can be transformed efficiently into a form admitting such structure. Without refactoring, even the cubic support of one ordinary clause already blocks this particular reweighting approach.
