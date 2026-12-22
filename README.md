# Black Swan Jeweled Math

A mathematical playground for SAT landscapes, golden-ratio rotations, quasicrystals, aperiodic tilings, and solution-preserving transformations.

The central question is visual and computational: **can we reshape an energy landscape so its satisfying points stay fixed while useful paths become easier to find?** This repository records the experiments, including failures, controls, and independent checks. It does not claim a proof of P=NP or RH. A standing tripwire in [CLAUDE.md](CLAUDE.md) says what to do if an experiment ever looks like evidence of P = NP: flag it at once, then run the controls. What to explore next is in the [roadmap](ROADMAP.md).

## Start with the pictures

Open [web/index.html](web/index.html) in a browser. Everything runs locally, including the controls; no server, account, or API key is required.

The same journey is also a web page: [`index.html`](index.html) at the repository root walks through every experiment with pictures of each lab, every claim tagged proven, open, or observed. With GitHub Pages turned on for this repository (Settings → Pages → Deploy from a branch → `main`, `/ (root)`), it is served at https://shadowalzazel.github.io/black-swan-jeweled-math/ and the labs at `/web/`. `.nojekyll` keeps Pages from running Jekyll. `node make_site_images.js` redraws the page's screenshots and `images/social_card.png` (needs Playwright).

| Explorer | What to try |
| --- | --- |
| [3SAT jewel](web/01_3sat_jewel.html) | Add clauses to a projected Boolean cube and compare solutions with a Hamiltonian walk. |
| [Quasicrystal lab](web/02_quasicrystal_lab.html) | Compare weight schedules and move a cut-and-project window. |
| [Tiling lab](web/03_tiling_lab.html) | Refine actual hat and pinwheel patches, inspect adaptive penalties, and explore coprime lattice points. |
| [Sweep results](web/04_sweep_results.html) | Compare constants and tilings on held-out formulas; inspect a fixed-weight trap and its adaptive escape. |
| [Complex Julia-SAT lab](web/05_complex_julia_sat.html) | The delivered two-plane view of Experiment 04: phasor field, winding probe, Möbius zoom. |
| [Conformal jewels](web/06_conformal_jewels.html) | Carry grids, hats, and pinwheels through eᶻ, z², tanh(z/2), or ℘; follow a tile between planes and apply Euler's identity. |
| [Energy jewels](web/07_energy_jewels.html) | The energy polynomial of a formula: its zeros, the flower it draws on the unit circle, and Cauchy's count of the solutions. |

## Repository layout

```text
experiments/
  01_initial_jewel/    First fixed-weight comparison and quasicrystal construction
  02_tiling_jewels/    Hat/pinwheel geometry and adaptive orientation weights
  03_golden_sweep/     Broad sweep, raw data, exact labels, audit, and toy obstruction
  04_complex_spectre/  Two-plane phasor solver, recorded benchmark, independent audit, Feigenbaum check
  05_counting_jewels/  Exact counting by contraction, deterministic starts, count-preserving rewrites, XOR look-alike
  06_black_swan_hybrid/ Recovered hybrid: exact XOR recognition, creative guidance, complete DPLL
  07_fourier_levels/   Older experiments redone through the Fourier levels of the energy
  08_harmonic_arclength/ Checks of the arclength lab (the Experiment 08 package is still to come)
  09_spectral_crystals/ Equal roughness, different structure: crystals, sampling, delayed memory
  10_boundaries_shadows/ Frontier counting, what a boundary must remember, cyclotomic shadow census
  11_3sat_boundaries/  What a 3SAT cut must carry: four Lemma Office packages (tilings, branching, affine, planar)
  12_topological_repair/ Winding, spectra and parity repair: topological transfer, tree discovery, the audit (incomplete)
archive/              Recovered material kept byte-for-byte, with its review
index.html            GitHub Pages front page (the journey)
images/               Lab screenshots and the social card used by index.html
web/                  Standalone interactive explorers
docs/                 Mathematical ideas, findings, and GitHub instructions
provenance.json       Source archive hashes and consolidation checks
requirements.txt      Python dependencies (NumPy, mpmath)
```

Each experiment directory preserves its original scripts, data, and notes. The five stages are kept separately so the development of the ideas remains reproducible. Later audits add files or opt-in switches beside the delivered code and say so; provenance.json records every change. Generated binaries and temporary files are ignored by Git.

## Reproduce the experiments

Use Python 3.11 or newer. The initial experiment and Experiment 04 need NumPy; their checks also use mpmath:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python experiments/01_initial_jewel/black_swan_experiments.py
```

On Windows, activate the environment with `.venv\Scripts\activate` instead. The tiling/adaptive script uses Python's standard library:

```sh
python experiments/02_tiling_jewels/tiling_adaptive.py
```

The full sweep uses a C++17 compiler named `g++`, plus Python's standard library:

```sh
python experiments/03_golden_sweep/run_sweep.py
python experiments/03_golden_sweep/permutation_stress.py
python experiments/03_golden_sweep/audit_checks.py
python experiments/03_golden_sweep/exhaustive_small.py
```

The complex-plane experiment, its audit, and the Feigenbaum check:

```sh
python experiments/04_complex_spectre/run_experiments.py
python experiments/04_complex_spectre/holomorphic_spectre_solver.py experiments/03_golden_sweep/missed_sat_instance_35.cnf --steps 4000 --tiles 16
python experiments/04_complex_spectre/audit_exp04.py
python experiments/04_complex_spectre/feigenbaum_renormalization.py
python experiments/05_counting_jewels/run_counting.py
python experiments/05_counting_jewels/run_search.py
python experiments/06_black_swan_hybrid/run_hybrid.py
python experiments/06_black_swan_hybrid/audit_hybrid.py
python experiments/07_fourier_levels/run_levels.py
python experiments/08_harmonic_arclength/check_lab08.py
python experiments/09_spectral_crystals/crystal_experiment.py
python experiments/09_spectral_crystals/delay_experiment.py
python experiments/09_spectral_crystals/tiling_modes.py
python experiments/09_spectral_crystals/audit_spectral.py
python experiments/09_spectral_crystals/integration_checks.py
python experiments/10_boundaries_shadows/boundary_dp.py
python experiments/10_boundaries_shadows/shadow_census.py
python experiments/10_boundaries_shadows/seam_algebra.py
python experiments/10_boundaries_shadows/audit_experiment.py
python experiments/10_boundaries_shadows/integration_checks.py
python experiments/11_3sat_boundaries/integration_checks.py
python experiments/12_topological_repair/integration_checks.py
```

Experiment 11's four packages keep their own replay commands, run from inside each package folder; [its report](experiments/11_3sat_boundaries/README.md) lists them. The planar package needs NetworkX and SciPy (`experiments/11_3sat_boundaries/3sat-planar-holomorphic/requirements.txt`), and its integration checks use SciPy.

Experiment 12's packages also keep their own replays; [its report](experiments/12_topological_repair/README.md) lists them. The tree-discovery replay needs the transformation-audit code, which has not arrived yet.

These commands regenerate results next to their scripts. To redraw the hat substitution from the retained authors' source, use Node.js:

```sh
node experiments/02_tiling_jewels/tiling_research/generate_hat_patch.js
python experiments/02_tiling_jewels/tiling_research/validate_hat_patches.py
python experiments/02_tiling_jewels/tiling_research/generate_pinwheel.py
```

## What the broad sweep found

The largest experiment contains 202 configurations, 96 formulas with 12–32 variables, and three starts each: **58,176 main searches**. A locked follow-up adds 1,548 relabeling records, including 387 identity replays. An exhaustive three-variable experiment adds 136,680 toy searches.

The training-selected experimental candidate used **13/8, pinwheel orientations, and normalized adaptive 3–4–1 weights**.

| Method | Held-out SAT starts | Fresh relabelings |
| --- | ---: | ---: |
| Selected pinwheel candidate | 120/129 | 354/387 |
| Plain Breakout | 116/129 | 352/387 |
| WalkSAT | 129/129 | 384/387 |

Every reported solution was checked independently. Exact labeling found 89 SAT and seven UNSAT formulas. These are modest generated cases; the results do not establish a special golden-ratio advantage, a runtime improvement, or a worst-case complexity bound.

The accompanying mathematical obstruction is narrower and exact: any fixed positive clause-position weights can be paired with seven three-variable clauses so strict one-bit descent stalls despite a unique solution. Adaptive weighting and escape moves are outside that obstruction.

Read [the full sweep report](experiments/03_golden_sweep/START_HERE.md) and [the experimental protocol](experiments/03_golden_sweep/ENGINE_README.md) before interpreting the numerical rankings.

## What the complex-plane experiment found

Experiment 04 lifts each formula to a complex phasor field F_Φ on a plane, screens tiles by winding numbers, zooms with a Möbius lens, and adds a Feigenbaum logistic driver. Its recorded benchmark reproduces exactly. The independent audit found:

* **Wrong instance size.** `missed_sat_instance_35.cnf` has 18 variables; the 35 is its instance id. The new solver and plain WalkSAT both solve it in all 100 seeds. It has exactly 9 solutions.
* **Not holomorphic.** F_Φ depends on z̄, so a winding number counts vortices minus antivortices; Cauchy's argument principle does not apply. Its zeros are not solutions: none of 58 zeros found on 40 formulas rounded to one.
* **A plane is a thin slice.** The disk shows 128 of the 262,144 assignments of the missed instance, and none of its solutions. In general, L lines make at most 1 + L + L(L−1)/2 cells, so seeing all 2^n assignments needs exponentially large frequencies.
* **The geometry stages do not help.** Random starts are as good or better, and 3–4× faster. A plain PRNG works as well as the Feigenbaum driver. Step counts match WalkSAT's. The reported 5.3× permutation gain is the best of 20 formulas and not significant overall.
* **The Feigenbaum numbers check out.** The quoted δ ratios are exactly those through period 512. δ, computed as the renormalization eigenvalue, is correct to 45 digits.

See [the Experiment 04 report](experiments/04_complex_spectre/README.md), [the delivered notes with audit marks](docs/COMPLEX_SPECTRE_NOTES.md), and [callbacks and next steps](docs/CALLBACKS_AND_NEXT_STEPS.md).

## Counting instead of searching

Experiment 05 takes its methods from a November 2026 discrete-log paper ([angles and caveats](docs/ANGLES_FROM_THE_DISCRETE_LOG_PAPER.md)): count solutions exactly by tensor contraction, derandomize with conditional expectations, rewrite formulas without changing their solution count, and test every trick on XOR-SAT, the look-alike that algebra solves at once. Read [the Experiment 05 report](experiments/05_counting_jewels/README.md) for the results.

Experiment 06, recovered from an unfinished run and verified on 2026-11-28, adds the algebraic side of that look-alike test. It recognizes XOR equations hidden inside CNF and solves them by Gaussian elimination with checkable contradiction certificates. Its DPLL savings come almost entirely from that polynomial island; the golden, tiling, zeta, Feigenbaum and Collatz schedules match a random variable order and their own shuffled control. Read [the Experiment 06 report](experiments/06_black_swan_hybrid/README.md).

A representation-theory aside, [weights from idempotents](docs/IDEMPOTENT_WEIGHTS.md), checks a Gelfand–Graev weights lemma and proposition on GL₂(F_q). It corrects one degree formula in the proof and finds the same positivity in Experiment 05's energy distribution and in the Fourier levels of a landscape.

Experiment 07 redoes the search and counting tests through those Fourier levels. The XOR look-alike's whole dip sits on level 3, where no clause weighting can move it. Johnson's starts help exactly when the level-1 hint is positive. WalkSAT goes where the low levels point. Tovey splitting pushes the hint up to level 2, and the golden ratio turns out to be the clause weighting that hides a planted solution from level 1. The look-alike's energy polynomial is an exact signed weight enumerator. Read [the Experiment 07 report](experiments/07_fourier_levels/README.md).

Experiments 08 and 09 ask what a measurement can see. The arclength lab shows that a short or folded path can stand for a long computation. The spectral crystals hold roughness fixed and change structure, on rings, tiling graphs and spheres, then test samplers and delayed clause memory. On the Boolean cube the same idea is a formula's mean Fourier level. The XOR look-alike is the roughest 3-CNF landscape possible, while planted, golden-hidden and random 3-SAT are about equally rough and very differently hard. See [Experiment 08's lab checks](experiments/08_harmonic_arclength/README.md) and [the Experiment 09 report](experiments/09_spectral_crystals/README.md).

Experiment 10 takes two methods from the Fang & Fox Lemma Office. It counts a formula by sweeping a cut and keeping only an exact table on the boundary: a small boundary makes a long structured formula countable, and a bad order makes the same formula intractable. It proves that a summary forgetting labels cannot support gluing, and it runs a complete census of cyclotomic shadows on ℤ₈, ℤ₁₂ and ℤ₁₆ to show which compressed signatures have actual sets behind them. Read [the Experiment 10 report](experiments/10_boundaries_shadows/README.md).

Experiment 11 gathers four Lemma Office packages that change the question a cut carries. On a square grid, a straight cut of height h must keep exactly F(h + 2) types (267,914,296 at 40 rows), because the seam relation has full rank over every field. Asking only which futures can still be completed keeps the same 6,240-clause input at a peak of 3,120 binary clauses. Two six-variable formulas with the same signed Gram matrix have 8 and 0 models, because the Gram matrix forgets the parity of signs at a vertex. A Penrose patch of 1,011 not-all-equal triangles, solved exactly by planar matching, loses exactly one factor when one sign is twisted. Every polynomial bound is for a named class, such as a binary residual, a small backdoor, a planar graph or a parity system of small rank. Outside its class each method returns UNKNOWN. The tripwire controls on unplanted threshold formulas grow exponentially, as they should. Read [the Experiment 11 report](experiments/11_3sat_boundaries/README.md).

Experiment 12 follows parity in two directions. On a 60 × 5 torus all 300 face checks pass, yet the four winding sectors cost 65, 5, 60 and 0, so two winding checks must be added back. Four Kac–Ward determinants count a 6 × 5 torus exactly (all 2³⁰ assignments, minimum 11, 4,980 minimizers), and three transfer operators give the golden, plastic and silver constants. As a repair problem, parity costs about 2^d for live dimension d along a tree of cuts. The Fano matroid and exact cover mark where that stops being easy. On unplanted threshold formulas d grows about like 1.1 n, and the genus of the pair graph about like n, so the tripwire stays quiet. The transformation-audit stage arrived without its code and proofs, and is marked incomplete. Read [the Experiment 12 report](experiments/12_topological_repair/README.md).

## Related journey

[Fleurdelys](https://shadowalzazel.github.io/fleurdelys-math/) is the related exploration of zeta flowers, Newton dynamics, prime spectra, and cycle eigenvectors. Black Swan Jeweled Math keeps the SAT and tiling experiments in their own repository.

The [Fang & Fox Lemma Office](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office) is where Experiments 10, 11 and 12 take their methods from. It reviewed each Experiment 11 package before the package came here, and it keeps its own work on Li's criterion, the Beal flowers and other targets. Its [web page](https://shadowalzazel.github.io/Fang-and-Fox-Lemma-Office/) collects the threads.

## Attribution and rights

The hat substitution source is by David Smith, Joseph Samuel Myers, Craig S. Kaplan, and Chaim Goodman-Strauss and collaborators, and retains its BSD-3-Clause license. Copies of that license accompany the relevant experiment data and source. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

This repository is under [LICENSE.md](LICENSE.md): all rights reserved, with training, research, internal use and downloading by Anthropic prohibited. Upstream third-party licenses remain in force for the material they cover.
