# From a ring of constraints to a Julia set

Take \(m\ge3\) visible bits around a ring. Two signed NAE factors with a private bit per edge enforce a preferred edge difference \(d_i\). If the difference is correct, both factors hold for either private-bit value. If the difference is wrong, exactly one factor fails for either value. A defect bit \(e_i\) is one when the difference is wrong.

The visible edge differences must XOR to zero. Therefore the defects must satisfy \(\bigoplus_i e_i=\bigoplus_i d_i=\delta\). Every valid defect pattern lifts to two visible assignments and \(2^m\) private completions. If the edge weights \(a_i\) are all positive, divide out this common factor and give a defect on edge \(i\) the generating weight \(a_i z\).

\[
P_\delta(z)
=\sum_{\oplus e_i=\delta}\prod_{e_i=1}(a_i z)
=\frac{\prod_i(1+a_i z)+(-1)^\delta\prod_i(1-a_i z)}{2}.
\]

For unit weights, the coefficient of \(z^k\) is \(\binom mk\) when \(k\equiv\delta\pmod2\), and zero otherwise. The implementation compares those coefficients, including lift multiplicities, against every assignment on the small rings of lengths 3 through 8 in both charge sectors.

## Iterate the ratio

Use the two sectors to define the rational map \(R=P_1/P_0\). Let \(C(z)=(1+z)/(1-z)\). Then

\[
C(R(z))=\prod_i\frac{1+a_i z}{1-a_i z}.
\]

For unit weights this is \(C(z)^m\). Thus \(R=C^{-1}\circ(w\mapsto w^m)\circ C\), with the imaginary axis and infinity as its Julia set. On that line, the Cayley coordinate has unit modulus and the angle is multiplied by \(m\). In normalized angle coordinates this shifts the base-\(m\) digits. It gives sensitive dependence and dense periodic points on the invariant circle. Off the line the two half-planes converge to the attracting fixed points \(-1\) and \(+1\).

The origin is fixed with multiplier \(m\). In the \(m=12\) numerical control, the seeds \(-10^{-12}\) and \(+10^{-12}\) move to approximately \(-0.999999964\) and \(+0.999999964\) by step 12. The analytic conjugacy explains the separation. The saved decimals illustrate it.

The origin is also where the defect-free coefficients distinguish the two problems. \(P_0(0)=1\) and \(P_1(0)=0\), while the ratio map constructed from both sectors is identical for either choice of the target charge. The feasible or infeasible verdict comes from which sector the constraints select.

## Change the inflations without losing the boundary

With \(w=C(z)\), set \(\alpha_i=(a_i-1)/(a_i+1)\). The conjugate map is a finite Blaschke product

\[
B(w)=\prod_i\frac{w-\alpha_i}{1-\alpha_i w}.
\]

The explorer alternates \(a_i=1\) with \(a_i=\varphi\). Its factors have \(\alpha_i=0\) or \(\varphi^{-3}\). At least two factors equal \(w\), and all other factors have modulus below one inside the disk. Iteration therefore converges to zero in the disk. The reciprocal identity \(B(1/w)=1/B(w)\) gives convergence to infinity in the exterior.

On the unit circle the derivative of the image angle is

\[
\sum_i\frac{1-\alpha_i^2}{|e^{it}-\alpha_i|^2}
\ \ge\ \sum_i\min(a_i,a_i^{-1}).
\]

For the 12-edge alternating case this lower bound is \(6+6/\varphi>1\). The shared basin boundary in the \(z\)-plane is still the imaginary axis on the sphere. The positions of the zeros and poles change. For \(z=iy\), the image before applying \(C^{-1}\) has angle \(2\sum_i\arctan(a_i y)\). Zeros of \(R\) occur at even multiples of \(\pi\) and poles at odd multiples. The explorer places those markers numerically and treats points extremely close to poles as infinity.

## Quadratic controls

The second map in the explorer is \(w\mapsto w^2+c\), with a parameter field and a movable seed. At \(c=0\) the unit circle is invariant, and on it the angle doubles. At \(c=-1\) the orbit \(0,-1,0\) is superattracting because the product of the derivatives includes zero. At \(c=-2\), the substitution \(w=2\cos\theta\) gives \(w^2-2=2\cos(2\theta)\) on \([-2,2]\). The rabbit preset gives an illustrative parameter near a period-three center.

The quadratic image records finite escape times. Dark colors indicate points that have yet to escape after the displayed number of iterations. These renderings explore sensitivity, basins and attraction. The combinatorial solvers and ring coefficient checks use exact arithmetic for their decisions.
