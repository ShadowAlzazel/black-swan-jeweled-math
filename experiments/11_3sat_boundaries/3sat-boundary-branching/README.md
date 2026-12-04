# Refactor the jewel, then transport its loop constraints

Black Swan Jeweled Math · Fang & Fox Lemma Office

The earlier static coordinate cut can require a linear number of fixed bits in every affine basis. Merging factors first can remove that obstruction. Adaptive decomposition can also keep decision depth small while a single global cut remains large. This experiment implements both transformations, adds exact phase counts on coupled flowers, and identifies the loop interactions that still carry unrestricted 3SAT.

![An exact edge-difference transformation and golden and complex transfer eigenvalues](transport_and_phase.png)

| Experiment | Exact result | Scope |
|---|---|---|
| 120-bit NAE chain | The original per-clause cut needs exactly 40 coordinates over every affine basis. Merging pairs reduces the formula to 118 binary clauses with zero branching. | Complementary clauses admit a simpler joint factorization. |
| Connected tree of petals | A 1,533-variable SAT control needs at least 256 ordinary global hits. Adaptive solving uses depth five. Its 1,537-variable UNSAT companion uses depth nine. | The separators and recursive components are found by a specified polynomial scan. |
| General 3SAT transport | Every source with \(n\) occurring variables and \(m\) clauses maps to signed NAE and then binary edge clauses plus cycle equations. Every local spanning-pair choice leaves at least \(m-n\) cycles in this encoding. | A rigorous obstruction to always obtaining one cycle by those choices. |
| Many parity channels | A 1,000-row system on 1,999 weighted bits contracts exactly through a dual path. A strict-CNF recognizer also counts a 6,003-variable, 6,001-clause petal instance. | Independent local weights and a recognized forest of dual row interactions. |
| Coupled cycle petals | Ordinary eigenvalues \(\varphi,-1/\varphi\) pair with parity eigenvalues \(e^{\pm2\pi i/3}\) in the unweighted case. | Exact counts from two transfer-matrix traces on a cycle. |

The guarantee for arbitrary 3SAT remains open. All returned SAT witnesses are checked against their original inputs. Complete case exhaustion or exact identities support UNSAT and zero counts. Each capped procedure can return UNKNOWN.

## Merge before choosing coordinates

The [all-bases note](ALL_BASES.md) proves the lower certificate for the old per-original-factor rule. Disjoint three-dimensional clause-normal spaces each need a nonzero intersection with the conditioned form space. Their independent directions force a linear cut parameter.

Complementary triples combine into a not-all-equal relation. On a chain,

\[
\operatorname{NAE}(x_i,x_{i+1},x_{i+2})
\iff y_i\lor y_{i+1},
\qquad y_i=x_i\oplus x_{i+1}.
\]

The differences together with one anchor are invertible coordinates. On a general chosen edge graph, a vertex lift exists exactly when every cycle has XOR zero. The [difference solver](difference_transport.py) handles forest and unicyclic components with the preceding exact binary and one-XOR algorithms. A frustrated triangle supplies a binary-satisfiable edge assignment that fails the required lift.

The [universal reduction](UNIVERSAL_REDUCTION.md) places every strict 3SAT formula into this framework with linear clause growth. A shared anchor and one selector per source clause preserve source witnesses. The proof of \(\mu\ge m-n\) explains why local edge choices alone leave a large consistency system on dense sources. It permits later refactorings and different encodings.

## Let independent regions share a depth budget

The [adaptive solver](adaptive_boundary.py) branches on a balanced separator, then solves variable-disjoint components independently. Its depth cap counts choices along a dependency path. Component counts add, while the two alternatives at a Boolean branch multiply the aggregate work by at most two. For cap \(d\), the running time is

\[
O\!\left(2^d\operatorname{poly}(L)\right),
\]

including separator selection, simplification and binary leaves. Logarithmic successful depth gives polynomial work. These are the depths attained by the implementation's deterministic choices. The existing backdoor-depth literature gives the broader framework. [Dreier, Ordyniak and Szeider](https://doi.org/10.1016/j.jcss.2024.103520)

The [adaptive note](ADAPTIVE_NOTES.md) describes the strict 3SAT families, their constructive depth certificates, independent model-count recurrence and UNKNOWN propagation controls.

## Sum the phase channels through a second boundary

The [phase experiment](PHASE_NOTES.md) couples the earlier private petals along a forest or cycle. Euler's identity writes one parity condition as two signed product evaluations. Leaf messages or \(2\times2\) transfer matrices evaluate those products exactly. For unweighted cycle covers,

\[
N_p=\frac{L_m+(-1)^p c_m}{2},
\qquad
c_m=\begin{cases}2&3\mid m,\\-1&3\nmid m,\end{cases}
\]

where \(L_m\) is a Lucas number and \(p\) is the required parity.

The [dual experiment](DUAL_PARITY.md) moves many supplied parity equations to a second factor graph. A formal \(2^R\)-term character sum contracts through two-entry messages if each input bit touches at most two supplied rows and the resulting dual graph is a forest. Parallel columns and dependent equations are included.

This advances exact counting for the stated affine-weighted class. Feasibility with independent nonnegative bit weights is already a Gaussian-elimination problem after pinning zero-weight choices. The unrestricted SAT difficulty enters through additional couplings between the input bits. The private-petal recognizer exposes the counting method through ordinary strict-CNF input and reports count and decision statuses separately.

## A combined decision entry point

[jewel_solver.py](jewel_solver.py) tries difference transport, the preceding affine chart, then adaptive decomposition. It checks the final witness through the original clauses.

With the preceding sibling directories present, use

```python
from jewel_solver import decide

result = decide(clauses, depth_limit=4, chart_budget=1)
```

The command line reads strict 3-CNF DIMACS.

```sh
python3 -B jewel_solver.py default_unknown.cnf --depth 4 --chart-budget 1
```

The supplied file is a seeded 18-variable, 77-clause SAT instance. Its satisfying assignment is recorded and checked in [jewel_results.json](jewel_results.json). At the default limits all three procedures return UNKNOWN. Raising the adaptive depth to six returns a checked SAT witness. This records the effect of the cap while leaving the unrestricted running-time question explicit.

At sufficiently large depth, the adaptive procedure is exhaustive. The combined solver's useful restricted bound is

\[
O\!\left((3^b+2^b+2^d)\operatorname{poly}(L)\right)
\]

for the supplied chart budget \(b\) and adaptive depth \(d\), together with the polynomial difference test. A proof that suitable logarithmic bounds can always be achieved would need an additional argument.

The [private-petal counter](petal_dual.py) has a separate normal entry point, `count_petal_forest(clauses)`. It returns a checked sparse witness and an exact count for recognized dual forests. A recognized consistent core may supply decision SAT while its unsupported count remains UNKNOWN. No floating-point equality is used for decisions or counts.

## Reproduce

Python 3.10 or newer and its standard library suffice for the numerical experiments. These new files depend on the preceding sibling directories `3sat-boundary-tilings` and `3sat-affine-boundary`. Matplotlib is needed only to regenerate the illustration.

```sh
python3 -B run_difference.py --verify
python3 -B run_adaptive.py --verify
python3 -B run_phase.py --verify
python3 -B run_dual.py --verify
python3 -B run_petal.py --verify
python3 -B run_reduction.py --verify
python3 -B run_jewel.py --verify
python3 -B plot_experiment.py
```

The scripts contain the formula generators and independent truth-table comparisons. JSON outputs record their exact statuses, counts and structural measurements. `NEW_FILES.json` hashes the delivered files except the manifest itself. Extract the new-content archive at the Fang & Fox repository root.
