# Experiment 09 — Spectral crystals, sampling, and delayed memory

The worldbuilding reference suggested a concrete question: **can two crystals have the same measured roughness and still hide very different structure?** This experiment turns that question into synthetic surfaces, finite tiling graphs, and controlled delayed-feedback tests. It uses the document as inspiration, not as a source of physical laws.

Open [the standalone crystal lab](../../web/09_spectral_crystal_lab.html). The offline page includes its data. The ZIP for this experiment contains only newly added files; it does not replace the repository's existing scripts, reports, navigation, or Git history.

## Installation and reproduction

Extract the new `experiments/`, `web/`, and `images/` paths into the Black Swan repository root. Open `web/09_spectral_crystal_lab.html` directly. To regenerate the results, use Python 3.11+ with the existing NumPy dependency:

```sh
python experiments/09_spectral_crystals/crystal_experiment.py
python experiments/09_spectral_crystals/delay_experiment.py
python experiments/09_spectral_crystals/tiling_modes.py
python experiments/09_spectral_crystals/audit_spectral.py
python experiments/09_spectral_crystals/build_lab.py
node experiments/09_spectral_crystals/validate_lab.js
```

The delay script uses the existing Experiment 05, 06, and 07 modules; the tiling script uses the existing Experiment 03 saved adjacency data. All are present in GitHub base `b03469cb79256a349502c37020969ecf7de699ea`. Experiment 08 is not required. The HTML can be viewed without those Python dependencies. Matplotlib is optional for `plot_crystals.py`, which regenerates `images/lab09_spectral_crystals.png`.

## 1. Equal variance does not mean equal spatial structure

For residual values delta_i placed on a graph, define the Dirichlet energy

    J(delta) = sum_(i,j in edges) (delta_i - delta_j)^2 = delta^T L delta,

where L=D-A is the unnormalized graph Laplacian with unit edge weights. This identity is **proven** by expanding the squares. Variance describes the spread of the values; J also depends on which values are neighbours.

**Observed, exact integer examples:** on a twelve-node ring, six +1 values followed by six -1 values give J=8. Alternating the same values gives J=48. Both have exactly the same histogram, mean, and variance. On a 64-node ring the clustered and alternating patterns give 8 and 256. A seeded shuffle is another same-histogram control.

On a ring, the Fourier form is

    J = n sum_k 4 sin^2(pi k/n) |FFT(delta)_k/n|^2.

The script checks this identity and Parseval's equality numerically. These are finite checks of known identities, not a new theorem about SAT.

### Actual hats and pinwheels

`tiling_modes.py` uses the existing saved hat, pinwheel, and square-grid adjacency graphs. It takes one low positive Laplacian eigenmode and one highest mode, centres each field, and scales each to RMS one. For an eigenmode with eigenvalue lambda, J=n lambda (**proven** by the quadratic-form identity).

| Finite patch | Nodes | High/low J ratio, approximately |
| --- | ---: | ---: |
| Hat | 169 | 118.54 |
| Pinwheel | 625 | 2159.48 |
| Square-grid control | 169 | 135.65 |

These are **observed** finite-graph decompositions. The two fields share variance, but need not share their histograms. The graphs have different sizes and spectra, so these numbers do not rank tilings as SAT solvers. Repeated eigenvalues permit different eigenvector bases; the invariant energies remain meaningful.

## 2. Matched-variance crystals on a sphere

The surface is a radial graph over unit directions u:

    p(u) = [50 mm + delta(u)] u,
    delta(u) = A sqrt(2 ell + 1) P_ell(u dot a),  A=1 mm.

P_ell is the Legendre polynomial and a is a unit axis. Under uniform sphere area, u dot a is uniform on [-1,1]. Legendre orthogonality gives mean(delta)=0 and variance(delta)=A^2 (**proven**). Thus changing ell changes spatial structure while keeping the continuum radial standard deviation exactly 1 mm. Peak amplitude is not matched; A denotes RMS amplitude.

The normalized angular-gradient energy is also known:

    (1/4pi) integral_sphere |gradient_sphere delta|^2 dOmega
      = ell(ell+1) A^2.

For ell=2,6,12,24, these energies are 6,42,156,600, despite equal variance. This follows from the Legendre differential equation and integration by parts (**proven**); the audit independently checks the polynomial integrals by Gaussian quadrature. The sphere, graph, and Boolean Walsh decompositions are different mathematical bases with a useful shared question: which modes carry the structure?

### Assay protocol

The main study contains **384 assays**: four degrees (2,6,12,24), eight paired random axes, three sample budgets (12,40,200), and four methods:

* A regular latitude/longitude grid with equal-area height strata.
* A Fibonacci/golden-angle sphere construction.
* Independent uniform random directions.
* Observed-only adaptive sampling: coverage scores are weighted using already measured radial values. Unmeasured field values are never consulted to choose the next point.

The adaptive routine causally builds 200 observations; the 12- and 40-point results use stopped prefixes. A fresh run stopped at either smaller budget gives the same prefix. This reuses measurement data across budgets; it is not three independent adaptive experiments. Candidate-distance and score operations are counted separately. Equal measurement counts do not imply equal total runtime or computational work.

An algebraic sphere is fitted by a normalized n-by-4 least-squares solve using `numpy.linalg.lstsq`, avoiding an explicit inverse of normal equations. A separate 4096-direction surface is reserved for held-out diagnostics; it never selects samples. All observations are noiseless in this round.

Three different statistics remain separate:

1. **Radial sample SD:** the measured perturbations around the known synthetic origin, compared with the analytic population SD of 1 mm.
2. **Fitted residual sample SD:** distances to the fitted sphere, measured on the assay points, with sample denominator n-1.
3. **Held-out residual SD/RMS:** distances to that same fitted sphere on the separate dense grid, with population denominator. This is a finite numerical diagnostic, not a rigorous whole-surface certificate.

### What happened

Across the main 32 shapes, mean absolute errors estimating the true radial SD were (**observed**, rounded):

| Measurements | Regular | Fibonacci | Random | Adaptive |
| --- | ---: | ---: | ---: | ---: |
| 12 | 0.179 | 0.156 | 0.140 | 0.127 |
| 40 | 0.081 | 0.059 | 0.077 | 0.081 |
| 200 | 0.025 | 0.020 | 0.038 | 0.069 |

Adaptive sampling can locate conspicuous deviations but preferentially samples extremes. Its raw spread estimate is consequently biased by the sampling policy. Finding defects and estimating overall roughness are different tasks; this experiment does not establish a universally best sampler.

### The symmetry check

All four main modes have even degree, so their surfaces are antipodally symmetric. The regular grids also contain antipodal point pairs. Their fitted centres are therefore exact by construction, a model–sampler symmetry match that would make a naive method ranking misleading.

A separate **96-assay control** uses odd degrees 3 and 13, four paired axes, and the same budgets and methods. The regular grid's exact-centre advantage disappears. At twelve measurements, its mean centre errors are about 0.851 mm and 1.528 mm; corresponding Fibonacci values are about 0.355 mm and 0.872 mm (**observed**, small finite control). For odd modes, a continuum algebraic reference centre is computed from polynomial moments rather than assumed zero. Results stay separate from the original study. Total sphere assays: **480**.

## 3. A deliberate sampling blind spot

For the circular cross-section h(theta)=3 sin(12 theta), the twelve equally spaced points theta_j=2pi j/12 all give zero (**proven**). The actual peak height is 3 and the population SD is 3/sqrt(2). Golden-angle and seeded random samples expose the corrugation in this selected example (**observed**).

This is an intentionally aligned adversarial case. It does not prove that golden or random sampling detects every surface defect. Any finite sample set can miss a smooth feature between its points when no bandwidth or regularity bound is imposed.

The scalar calibration example from the reference is also reproduced with a strict calibration/test split: the +14 value is held out while fences are calculated. Adding a -20 calibration value widens the half-mean upper fence from about 11.59 to 16.84, allowing the held-out +14 value through. The median-of-halves comparison still flags it in this example (**observed**). These scalar numbers are not treated as physically consistent residuals of the document's RMS sphere formula.

## 4. Residue as memory; lag as stale feedback

Two complementary tests separate geometry from feedback.

First, the linear toy is

    x_(t+1) = x_t - eta x_(t-tau), with initial history x_t=1 for t<=0.

For tau=0, stability requires 0<eta<2. For tau=1 the characteristic equation is r^2-r+eta=0 and stability requires 0<eta<1 (**proven** for positive eta). With eta=1.2, the undelayed value contracts by -0.2 each step, while the delayed roots have modulus sqrt(1.2)>1. Sixteen finite trajectories are recorded; no general stability classification is inferred for larger delays.

Second, the SAT ablation gives each clause a nonnegative memory:

    r_j(t+1) = 0.9 r_j(t) + 0.5 u_j(x_(max(0,t-tau))),
    w_j(t+1) = 1 + r_j(t+1).

Here u_j records an actual clause violation. Starting from zero memory gives 1<=w_j<=6 (**proven** by induction/geometric summation). Thus zero current weighted energy still means all current clauses are satisfied. Only the reinforcement history is delayed; current clause truth and candidate scores always use the current assignment. A stale sphere position by itself would not deform the sphere; this test delays feedback, a different mechanism.

The bounded heuristic chooses a current violated clause, evaluates its possible flips under current positive weights, and uses a fixed 20% random escape probability. Unit weights use the same implementation as an ablation. This is not a work-matched comparison with a different WalkSAT implementation.

There are 13 formulas: twelve generated planted, golden-hidden, unplanted, and XOR examples on 12/18/24 variables, plus a three-variable UNSAT control forbidding all eight assignments. Each has two starts and five configurations: **130 runs** at a 128-flip cap.

| Configuration | SAT | UNKNOWN | Total consumed flips | Full-clause examinations |
| --- | ---: | ---: | ---: | ---: |
| Unit weights | 13 | 13 | 1950 | 564980 |
| Memory, lag 0 | 17 | 9 | 1444 | 395536 |
| Memory, lag 1 | 19 | 7 | 1204 | 324240 |
| Memory, lag 4 | 17 | 9 | 1399 | 382432 |
| Memory, lag 16 | 20 | 6 | 1305 | 357912 |

These are **observed** outcomes on a tiny generated batch. The twelve generated formulas happened to be SAT. All ten searches of the explicit UNSAT control remained UNKNOWN; the heuristic never calls failure UNSAT. Independent verification checks 86 witnesses and 7432 state energies.

Delay did not uniformly harm this heuristic. The lag-16 variant solved the most starts, while lag 1 consumed fewer clause examinations in this batch. Choosing a preferred delay from this table would be post-hoc selection requiring fresh locked tests. Memory scalar updates, start construction, exact labelling, verification, and Python overhead are not all included in the clause counter; no end-to-end speed ranking or scaling claim follows.

## 5. Mathematical corrections retained from the reference

* With r_i=|p_i-c|, R=sqrt(mean r_i^2), and delta_i=r_i-R, the identity 2R mean(delta)+mean(delta^2)=0 forces mean(delta)<=0 (**proven**). The reference's supplied positive-mean scalar fixture cannot be residuals of that radius formula. The script reports its impossible implied radius rather than silently treating it as valid geometry.
* Rigid translation and rotation preserve radial residuals after refitting (**proven**, numerically checked). Motion blur, deformation, a fixed incorrect centre, or stale feedback are additional mechanisms that can worsen a result.
* Four coplanar points do not determine a unique sphere. Rank deficiency is explicitly reported; a point count of four alone is insufficient.
* An equatorial blind band belongs to a chosen z(x,y) coordinate chart. The implicit sphere fit used here does not require the surface to be a single-valued height function.

## Scope, files, and sources

`crystal_experiment.py`, `delay_experiment.py`, and `tiling_modes.py` produce the three main result JSON files. `audit_spectral.py` contains independent numerical/algebraic checks; its output is `audit_results.json`. `build_lab.py` embeds data in the offline explorer. `validate_lab.js` exercises the actual page logic in a minimal DOM fixture; `web_checks.json` explicitly records whether browser rendering was available. `plot_crystals.py` exports a mathematical figure rather than a browser screenshot. `NEW_FILES.json` records package file hashes and dependencies.

Existing experiments are not modified or rerun. The worldbuilding reference is not redistributed. Its narrative claims are not adopted as science. Core runtime dependencies remain NumPy plus the existing repository modules; plots optionally use Matplotlib, and the JavaScript functional checks use Node.

Primary mathematical references:

* [NIST DLMF 18.3](https://dlmf.nist.gov/18.3), Legendre orthogonality, weight 1 and norm 2/(2ell+1).
* [NIST DLMF 14.2](https://dlmf.nist.gov/14.2), Legendre differential equations.
* [NIST DLMF 14.30](https://dlmf.nist.gov/14.30), spherical harmonics and their normalization.
* Existing saved tiling adjacency: `experiments/03_golden_sweep/tiling_templates.json`; the original hat substitution's attribution and retained BSD-3-Clause license remain in the repository's third-party notices. Only new analysis and results are included in this update.

**Open:** whether these spectra or memory policies can improve inference/search on substantially harder, independently chosen inputs at matched total work. This experiment supplies no P = NP result, no physical theory of magic, and no universal surface certificate.

## Integration checks (2026-11-29)

This section was added when the package was merged into the repository. The sections above are as delivered.

* **Reproduction.** The package records NumPy 2.3.5; the scripts were run with 2.5.3 in a clean copy of the repository at `b03469c`. All six ran in about five seconds in total.
  * `delay_results.json` and `web_checks.json` came out byte-identical.
  * The crystal, tiling and audit results differ only by floating-point roundoff, at most 8 × 10⁻¹³ absolute.
  * The lab's code is identical, and its embedded data differs by at most 1.5 × 10⁻¹³.
* **Browser rendering**, which the package could not test. In Chromium at 1200 px and 390 px, all 27 control settings render with no console errors, no horizontal overflow and no NaN.
* **Independent checks.** All seven checks in `integration_checks.py` (output `integration_checks.json`) pass.
  * **C1.** Every stored sample point of the 48 recorded cases lies on its surface. The check uses NumPy's Legendre class rather than the package's recurrence, and the error is at most 2.4 × 10⁻¹³ mm. A refit by normal equations agrees with the stored centres and radii.
  * **C2.** Both error tables re-aggregate exactly from the 384 + 96 per-assay records.
  * **C3.** The tiling ratios 118.54, 2159.48 and 135.65 follow from the Laplacian eigenvalues.
  * **C4.** Mean 0, variance 1 and gradient energy ℓ(ℓ + 1) hold to 40 digits for ℓ = 2, 3, 6, 12, 13 and 24.
  * **C5.** The delay table recounts exactly. Paired by formula and start, every discordant pair favours memory: 4–0 at lag 0, 6–0 at lag 1, 4–0 at lag 4 and 7–0 at lag 16 (exact McNemar p = 0.125, 0.031, 0.125 and 0.016). None survives a Bonferroni correction for four comparisons (0.0125), and the lags cannot be told apart. The direction, memory over fixed weights, matches Experiment 02's adaptive weights (**observed**).
  * **C6, a bridge to Experiment 07.**
    * On the cube {0,1}ⁿ, the Walsh characters are the graph Laplacian's eigenvectors, with eigenvalue 2|S|. So a CNF energy's Dirichlet energy is 2ⁿ Σ_S 2|S| Ê(S)² (**proven**; checked by brute force at n = 10).
    * Its mean level, the Dirichlet energy divided by twice the variance, is at most 3 for 3-CNF, with equality exactly when all variance sits on level 3. The XOR look-alike attains it, so it is the roughest 3-CNF landscape for its variance (**proven**).
    * Planted, golden-hidden, two-hidden and random 3-SAT all sit near 1.6–1.7 (**observed**, n = 200). Their roughness is about equal and their difficulty is very different. Section 1's lesson about crystals holds for SAT landscapes too: equal roughness does not mean equal structure. Experiment 07's hint shares are what separate these families.
  * **C7.** The reference's one-sided-cap example reads large. With the same algebraic fit and an RMS radius, simulated caps read small, from 49.996 mm down to 47.37 mm on a 50 mm sphere, with the centre pulled toward the cap. This is the known short-arc bias of algebraic fits (**observed**, 200 trials per setting).
