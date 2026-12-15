# Golden and plastic transfer spectra

The activity \(z\) is a formal weight for a local tiling choice. At positive integer weights, the trace of the transfer matrix counts weighted cyclic tilings. At complex weights, the same polynomial records exact cancellation. The matrix entries are polynomial in \(z\). Its individual eigenvalues can exchange under continuation, and the trace returns to the same value.

## Two states and the golden ratio

On a labelled cycle, assign binary bits and forbid adjacent ones. Mark each one with \(z\). The closed-walk transfer is

\[
F(z)=\begin{pmatrix}1&z\\1&0\end{pmatrix},
\qquad
\lambda_\pm=\frac{1\pm\sqrt{1+4z}}{2}.
\]

At \(z=1\), the roots are \(\varphi,-1/\varphi\). At \(z=-1\) they are \(e^{\pm i\pi/3}\), so \(\operatorname{tr}F(-1)^L=2\cos(L\pi/3)\). A loop around \(-1/4\) exchanges the roots.

The zeros of \(Q_L(z)=\operatorname{tr}F(z)^L\) satisfy \((\lambda_-/\lambda_+)^L=-1\). Since the roots sum to one, a ratio \(e^{it}\) gives \(z=-1/(4\cos^2(t/2))\). Taking \(t=(2j+1)\pi/L\) for \(j=0,\ldots,\lfloor L/2\rfloor-1\) gives all finite zeros. They lie below \(-1/4\) on the negative real axis. The trace has degree \(\lfloor L/2\rfloor\) because this is the maximum number of ones in a cyclic word. The discussion here uses \(L\ge3\).

## Three states and the plastic constant

Also forbid three consecutive zeros. The distance from each one to the next is now either two or three. Binary clauses enforce the first rule and strict positive three-literal clauses enforce the second. Each binary clause \(D\) can be expanded to \((D\lor g)\land(D\lor\neg g)\) with a distinct private guard. That supplies a strict 3SAT formula and \(2^L\) extensions per visible cyclic word. The polynomial below counts the visible words.

Use the number of zeros since the last one as the state, in order \(0,1,2\). Give a length-three gap weight \(z\) at the transition \(2\to0\). Then

\[
T(z)=\begin{pmatrix}0&1&0\\1&0&1\\z&0&0\end{pmatrix},
\qquad
\det(\lambda I-T(z))=\lambda^3-\lambda-z.
\]

The largest eigenvalue at \(z=1\) is the plastic constant \(1.324717957\ldots\). The trace \(P_L(z)=\operatorname{tr}T(z)^L\) satisfies \(P_L=P_{L-2}+zP_{L-3}\), with \(P_0=3,P_1=0,P_2=2\). An independent count comes from marking a tile start. If there are \(a\) length-two tiles and \(b\) length-three tiles, a labelled cycle has

\[
[z^b]P_L(z)=\frac{L}{a+b}\binom{a+b}{b},
\qquad 2a+3b=L.
\]

To see this, choose the marked starting position in \(L\) ways, arrange the lengths around the cycle, then divide by the \(a+b\) places the resulting tiling could have been marked. This also gives the degree and the parity of each exponent. These are the transfer counts of a specific constrained family.

### Two holomorphic branch exchanges

The eigenvalue projection is \(z=\lambda^3-\lambda\). Its critical points \(\lambda=\pm1/\sqrt3\) give branch values \(\mp2/(3\sqrt3)\). The local Taylor series starts with a nonzero quadratic term at either critical point. A loop around the branch value therefore exchanges two sheets. Starting at \(z=0\) with ordered roots \((-1,0,1)\), a loop around the positive value exchanges \(-1\) and \(0\), and a loop around the negative value exchanges \(0\) and \(1\). These exchanges do not commute.

The repeated roots at either branch value are subdominant. At the positive value the repeated root is \(-1/\sqrt3\) and the third root is \(2/\sqrt3\). Thus the branch points need not control trace cancellations. The explorer shows the numerical continuation of each sheet. The exchanges follow independently from the quadratic expansions and the ordering of the real roots.

### Every trace zero is imaginary

Suppose \(\lambda_1,\lambda_2\) have equal maximal modulus, and let \(\lambda_2=e^{it}\lambda_1\). By Viète's relations the third root is \(-(1+e^{it})\lambda_1\), and

\[
\lambda_1^2(1+e^{it}+e^{2it})=1.
\]

Dominance requires \(2\pi/3<t<4\pi/3\). The endpoints make the left side zero. Write \(s=\cos(t/2)\), \(D=1-4s^2\). Up to an overall sign, the three roots are

\[
\frac{i e^{-it/2}}{\sqrt D},\quad
\frac{i e^{it/2}}{\sqrt D},\quad
\frac{-2is}{\sqrt D},
\qquad z=\frac{2is}{D^{3/2}}.
\]

The corresponding imaginary part increases strictly as \(s\) runs from \(-1/2\) to \(1/2\), with limits \(-\infty,+\infty\). This proves that the equal-dominant-modulus locus is exactly the imaginary axis.

Those same roots give an exact identity on the axis:

\[
i^{-L}D^{L/2}P_L\!\left(\frac{2is}{D^{3/2}}\right)
=2\cos(Lt/2)+(-2s)^L.
\]

At each interior grid angle \(t=2\pi k/L\), the sign of the right side is \((-1)^k\), since \(|2s|<1\). Consecutive markers therefore bracket distinct zeros. If \(L=3q\), include the endpoint angles as sign markers using the limiting values \(3(-1)^q,3\). If \(L=3q+1\), there are \(q\) interior markers. If \(L=3q+2\), there are \(q+1\). The resulting counts of sign changes are \(q,q-1,q\), respectively. These are exactly the trace degrees from the tile count. Thus every zero is simple and imaginary for every \(L\ge3\). In the case \(L=4\) the trace is constant. The marker spacing tends to zero, so these zeros become dense on each bounded part of the imaginary axis.

The general relationship between dominant eigenvalues and limiting zeros is studied by Beraha, Kahane and Weiss. Here the sign argument also gives the finite-length zeros' exact location on a line. Bisection supplies the plotted coordinates. [Beraha, Kahane and Weiss](https://pmc.ncbi.nlm.nih.gov/articles/PMC388687/)

## Checks and interpretation

[transfer_spectra.py](transfer_spectra.py) compares the two exact coefficient formulas through length 200, checks ten small cyclic truth tables, and checks the numerical root locations and branch tracks. The exact root-line and branch-exchange proofs hold without the plotted samples. Complex cancellation in a weighted trace and a discrete zero-cost assignment are separate statements. A SAT witness comes from the constraints and their lift.
