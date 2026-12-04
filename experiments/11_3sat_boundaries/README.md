# Experiment 11 — What a 3SAT cut must carry

Experiment 10 swept a cut through a formula and kept an exact table on the boundary. Experiment 11 gathers four packages from the Fang & Fox Lemma Office that change the question the cut carries: the whole relation between past and future, only which futures can still be completed, or a parity. Each package opens with "Black Swan Jeweled Math · Fang & Fox Lemma Office" (the affine one with "Fang & Fox Lemma Office · Black Swan methods experiment"), and the Lemma Office reviewed each one before it came here.

The four folders are kept byte for byte as delivered, with their own READMEs, proofs, code and results. Their names are kept too, because the packages import one another as siblings. This report, `integration_checks.py` and `integration_checks.json` were added when the experiment was integrated (2026-12-04).

Open [the planar lab](3sat-planar-holomorphic/planar_holomorphic_lab.html), which runs offline. It is card 11 on the [lab index](../../web/index.html).

## The four packages

| Package | Its question | Exact results, as delivered | Office review |
| --- | --- | --- | --- |
| [Boundary tilings](3sat-boundary-tilings/README.md) | How much must a 3SAT tile remember? | A straight cut through an h-row grid has exactly F(h + 2) live continuation types, 267,914,296 at 40 rows. The seam relation has rank F(h + 2) over every field, so no change of basis on either side compresses it, and every sweep order of an h × h grid has a cut that needs at least 2^(h/96) types. Asking only which futures can be completed decides the same 6,240-clause input with a peak of 3,120 binary clauses. | [review](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/1cccb7ae321487668b47fc4936c7813ce8ffe554/results/3sat-boundary-tilings/OFFICE_REVIEW.md) |
| [Boundary branching](3sat-boundary-branching/README.md) | How do refactoring and transport change the cut? | Merging complementary clauses turns a 120-bit not-all-equal chain, whose per-clause cut needs 40 coordinates in every affine basis, into 118 binary clauses with no branching. Adaptive decomposition decides a 1,533-variable tree of petals at depth 5, and its 1,537-variable UNSAT companion at depth 9, where a global cut needs at least 256 hits. Every 3SAT formula transports to binary edge clauses plus cycle equations, and every local choice in that encoding leaves at least m − n of them. On coupled cycle petals the golden ratio sets the count and cube roots of unity the parity correction. | [review](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/1cccb7ae321487668b47fc4936c7813ce8ffe554/results/3sat-boundary-branching/OFFICE_REVIEW.md) |
| [Affine boundary](3sat-affine-boundary/README.md) | Which part of a 3SAT boundary survives a spectral projection? | Two strict 3-CNF formulas on six variables have the same signed Gram matrix 8I₆; one has 8 models and the other 0. The datum the matrix loses is the parity of the three signs at a vertex. Keeping joint signs gives an exact counter whose work is about 2^r for residual rank r. | [review](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/1cccb7ae321487668b47fc4936c7813ce8ffe554/results/3sat-affine-boundary/OFFICE_REVIEW.md) |
| [Planar and holomorphic](3sat-planar-holomorphic/README.md) | Which tilings are easy, and what do signed costs and dynamics see? | Planar not-all-equal patches are solved exactly by minimum-weight matching. On a Penrose patch of 1,011 triangles, twisting one sign costs exactly one factor. Binary clauses plus a parity system of rank r are decided in n^O(r) time by unions of implication closures, which proves the transported Fano plane UNSAT at rank 8. A ring's defect ratio, iterated on the complex plane, is a negative control. | [review](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/1cccb7ae321487668b47fc4936c7813ce8ffe554/results/3sat-planar-holomorphic/OFFICE_REVIEW.md) |

Every package states the same limit. Each polynomial bound holds for a named class: a binary residual, a small backdoor, a planar active graph, or a parity system of small rank. Outside that class the code returns UNKNOWN. Nothing is claimed about P versus NP.

## What is known and what is useful

Condensed from the Lemma Office reviews:

* **Known**, and cited by the packages: decision-diagram lower bounds for graph CNFs (Bova–Slivovsky), variable elimination (Eén–Biere), strong backdoors into 2-CNF (Pfandler–Rümmele–Szeider), 2-SAT with one parity row (Stroeks–Terhal), Tseitin formulas, XOR-aware solving (Nawrocki et al.), Barahona's planar Ising and max-cut construction, planar NAE-3SAT in polynomial time (Moret 1988), and the Robinson-triangle Penrose subdivision.
* **Useful.**
  * A boundary can carry different questions. The labelled relation is exponential even after changes of basis, while the existential projection stays polynomial when the rest is binary clauses (**proven**).
  * Hardness has an address: parity rows that interact with binary clauses. The selector encoding and the m − n cycle equations put every 3SAT formula in that form (**proven**).
  * A spectral control: the signed incidence Gram matrix cannot see satisfiability (**proven**).
  * A clean benchmark pair: one twisted literal turns a SAT Penrose patch with hundreds of independent cycles into an UNSAT one, at a cost of exactly one factor (**proven** for the given patches).
  * An honest negative control: both sectors of the ring give the same rational map, so the answer is in which sector the constraints select, not in the dynamics (**proven**).
* **An Office remark.** Binary clauses plus parity rows of rank r is W[1]-hard with parameter r, by a reduction from multicoloured clique. So the n^O(r) closure method has essentially the best possible dependence on r, unless the Exponential Time Hypothesis fails (**proven** by a standard reduction; the second statement assumes ETH).

## Reproduce

Each package runs from its own folder with Python 3.10 or newer (3.11 for the planar package). The tilings, branching and affine packages need only the standard library. The planar package needs NetworkX and SciPy (`requirements.txt` in its folder), and the plots need Matplotlib.

```sh
cd experiments/11_3sat_boundaries/3sat-boundary-tilings
python3 -B run_experiments.py --verify
python3 -B run_one_xor.py --verify
python3 -B orbit_boundary.py --verify
python3 -B run_affine_chart.py --verify

cd ../3sat-boundary-branching
python3 -B run_difference.py --verify
python3 -B run_adaptive.py --verify
python3 -B run_phase.py --verify
python3 -B run_dual.py --verify
python3 -B run_petal.py --verify
python3 -B run_reduction.py --verify
python3 -B run_jewel.py --verify

cd ../3sat-planar-holomorphic
python3 -B run_planar.py --verify
python3 -B run_reweight.py --verify
python3 -B run_closure.py --verify

cd ../3sat-affine-boundary
python3 run_experiments.py      # rewrites sat_results.json and the four .cnf inputs
```

Then, from the repository root:

```sh
python experiments/11_3sat_boundaries/integration_checks.py
```

The integration checks need NumPy and SciPy and took about 11 minutes here, most of it in T1's integer programs and backdoor searches. They rewrite `integration_checks.json` after every section.

Some package READMEs say to extract them "at the Fang & Fox repository root". Here they live under `experiments/11_3sat_boundaries/`, and the sibling imports work the same way. One delivered link does not resolve here: the affine package's README links to `../beal-flowers/05_transport_pullback/README.md`, its Beal companion, which stays in the Lemma Office as [Beal Stage 05](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/1cccb7ae321487668b47fc4936c7813ce8ffe554/results/beal-flowers/05_transport_pullback/README.md).

## Integration checks (2026-12-04)

* **Reproduction.** In clean copies of the repository at `98f5b1f`, the import commit, all 14 `--verify` replays pass and leave the folders unchanged. Run without `--verify`, together with the affine package's `run_experiments.py`, the same scripts regenerate every result file, the four DIMACS inputs and the lab byte for byte. The README examples (`affine_sat.py` on two inputs, `jewel_solver.py` on the UNKNOWN example) run as documented. The three Matplotlib figures, redrawn, differ only in text rendering.
* **Browser rendering.** In Chromium at 1200 px and 390 px, the planar lab renders all 29 control settings at each width (each patch with and without the twist, every map, weight scheme, ring order and preset, and four parameter values) with no console errors, no horizontal overflow, no NaN and no network requests.
* **Independent checks.** `integration_checks.py` writes `integration_checks.json`, and every check passes. It reaches the packages' claims through Black Swan's own tools. Package code only builds instances (the DIMACS files, the trees of flowers, the selector encoding) and, in T1–T3, is the method under test.
  * **K1, counts.** Experiment 05's exact contraction counts the affine package's four inputs as 8, 0, 1,924,145,348,608 (7 · 2³⁸) and 48, and Experiment 06's DPLL confirms the zero. The branching package's UNKNOWN example (18 variables, 77 clauses) has 26 solutions, and DPLL agrees that it is SAT. Twelve disjoint clauses give 7¹² = 13,841,287,201. The trees of flowers of heights 0 to 8 match their recurrence, up to a 1,292-bit count on 1,533 variables, and their bad-leaf companions count 0. DPLL confirms the zeros up to 100 variables; above that the exact count is the certificate. Plain DPLL also shows why the branching package splits components. On the bad-leaf trees it needs 39 nodes at height 2 (25 variables), 23,651 at height 4 (97) and more than 200,000 at height 6 (385), while the package's adaptive solver decides the 1,537-variable tree at depth 9 (**observed**).
  * **K2, Experiment 06's XOR kernel.** It finds the odd tetrahedron's 0 = 1 certificate, a sum of 4 rows. On the three satisfiable inputs, the counting lemma #F = 2^(k − r) Σ_s [H(s)], rebuilt from the kernel basis that Experiment 06 returns, gives 8, 7 · 2³⁸ and 48 again (kernel dimensions 3, 41, 6).
  * **K3, Experiment 07's levels.** The even and odd tetrahedra have the same Walsh level weights, all on level 3, no level-1 hint and the same signed Gram matrix 8I₆, yet 8 and 0 models. Neither the levels nor the Gram matrix can tell them apart.
  * **K4, Experiment 10's boundary table on the grid seam.** On the tilings package's grid formula (a vertex cover, each edge written as two strict clauses with a guard), swept column by column, every straight cut of an h-row grid keeps exactly F(h + 2) table entries over a frontier of h variables. This holds on all 8 grids tried: 2 × 2, 3 × 3, 4 × 4, 5 × 5, 6 × 6, 7 × 7, 10 × 5 and 12 × 4. The package's full-rank theorem makes F(h + 2) the least that any exact summary can keep at such a cut, so Experiment 10's table is optimal there. Every count equals 2^E times the number of independent sets of the grid, computed by a transfer matrix and equal to OEIS A006506 on the squares, and Experiment 05's contraction agrees.
* **A repair to Experiment 05.** K1 found that `counting.py` kept only twelve primes for its Chinese remaindering, so a count of about 2^372 or more (possible from 372 variables on) came back reduced modulo their product, with no warning. The prime list now grows on demand. For 358 variables or fewer the primes are exactly the old ones, so no earlier recorded count changes; the largest had 169 variables. Experiment 05's report has a dated note, and `provenance.json` records the change.
* **Connections to earlier experiments.**
  * Experiment 10's frontier table is optimal on straight grid cuts (K4), and the tilings package proves why it still blows up: F(h + 2) grows like φ^h, the same golden ratio that Experiment 10 found in the Spectre seam rule.
  * K3 is Experiment 07's lesson in its sharpest form: equal level weights and equal Gram matrices, 8 models against 0. Experiment 09 found the same with equal roughness, and Experiment 10 with equal boundary histograms.
  * The selector encoding puts every 3-SAT formula next to Experiment 06's parity island: binary clauses plus independent parity triples. Gaussian elimination alone finds nothing there, since the rank is m and there is no 0 = 1 certificate. The hardness is in the interaction, which is the 3-SAT side of the roadmap's R12.
  * The backdoor budget τ is a minimum hitting set of the clauses. On threshold formulas it is about n/2 (T1), alongside Experiment 05's elimination width of about 0.69 n. Both say that random formulas have no small interface.

## The P = NP tripwire

CLAUDE.md asks that every method with a polynomial bound be tried where its class conditions fail. Three packages give polynomial bounds for named classes, so T1–T3 run them on unplanted random 3-SAT at the threshold α = 4.26, with Black Swan's generator (`formulas.random_3sat`).

**T1, the budgeted backdoor search** (tilings package). It branches on a set of variables that meets every clause and solves the 2-CNF that remains, so its work is about 2^τ, where τ is the smallest such set. Integer programming gives τ, and brute force agrees on all 6 formulas with n ≤ 16. On 9 formulas with n = 12, 16 and 20 the package returns UNKNOWN at budget τ − 1 and, at budget τ, the same answer as DPLL.

| n | clauses | τ on five formulas | mean τ/n |
| ---: | ---: | --- | ---: |
| 20 | 85 | 10, 10, 9, 10, 10 | 0.49 |
| 30 | 128 | 15, 15, 15, 15, 15 | 0.50 |
| 40 | 170 | 19, 19, 20, 21, 19 | 0.49 |
| 50 | 213 | 24, 24, 25, 25, 25 | 0.49 |
| 60 | 256 | 31, 30, 30, 30, 30 | 0.50 |
| 80 | 341 | 40, 39, 40, 40, 39 | 0.49 |
| 100 | 426 | 48, 49, 49, 48, 49 | 0.49 |

τ/n stays between 0.49 and 0.50, so the search costs about 2^(n/2) (**observed**). A linear τ is expected: the variables outside a hitting set form an independent set of the clause hypergraph, and a random hypergraph at constant density has no independent set covering nearly all variables.

**T2, the combined jewel solver** (branching package). For each size, the first five UNSAT formulas (by DPLL) were decided at the smallest depth that works, with a 120-second time box per formula.

| n | clauses | deciding depths | median branch nodes | median DPLL nodes (Experiment 06) |
| ---: | ---: | --- | ---: | ---: |
| 20 | 85 | 5, 4, 4, 4, 4 | 9 | 17 |
| 30 | 128 | 6, 9, 7, 9, 6 | 16 | 35 |
| 40 | 170 | 6, 9, 9, 7, 8 | 25 | 59 |
| 50 | 213 | 11, 11, 11, 8, 14 | 63 | 127 |
| 60 | 256 | 12, 14, 14, 11, 15 | 122 | 233 |

The fitted slope of log₂(median branch nodes) is 0.095 per variable, so the work doubles about every 10.5 variables, the same exponential rate as DPLL, whose medians fit 0.094 per variable (**observed**). This is what theory predicts. On these formulas the solver decides through its adaptive part, which only propagates units, folds complementary pairs, resolves binary clauses and branches. So each UNSAT run is a tree-like resolution refutation of size about the number of branch nodes times a polynomial, and random 3-CNF needs tree-like refutations of exponential size with high probability (**proven** asymptotically: Ben-Sasson–Wigderson 2001, extending Chvátal–Szemerédi 1988 to every constant density).

**T3, the parity methods** (affine and planar packages). On two of the T2 formulas for each n in 20, 30, 40, 50, 60, the affine counter's residual rank is n, and the selector encoding's parity rows have full rank m (one triple per clause, on disjoint variables). Both methods cost exponentially in that rank. Within its cap of rank 20 the affine counter answers, and it agrees with DPLL that the formulas are UNSAT; that happens only at n = 20. Above their caps (rank 20 and rank 8) both return UNKNOWN (**observed**; the parity rank is m by construction).

**Verdict: the tripwire does not fire.** How far this was checked, against the five checks in CLAUDE.md:

1. **Controls.** The jewel solver's branch nodes sit beside Experiment 06's DPLL on the same formulas and grow at the same exponential rate (0.095 against 0.094 doublings per variable).
2. **Look-alike.** Not needed to clear these methods: none of them looks fast on 3-SAT. The parity methods are algebraic and solve XOR-SAT by design, as Experiment 06 does.
3. **Scaling.** Fitted on unplanted formulas at the threshold, n = 20 to 60 for the jewel solver and up to 100 for the backdoor budget. All grow exponentially.
4. **Certificates.** Every UNSAT label comes from Experiment 06's complete DPLL, and every UNSAT answer of the package methods agrees with it.
5. **Literature.** Tree-like resolution lower bounds for random 3-CNF (above), strong-backdoor sizes, and the W[1]-hardness of parity rank all predict what we see.

## Next question

**Open:** a cut can carry the whole relation (exponential on grids), existence (polynomial for binary residuals) or a parity (exponential in its rank). Is there a question in between that a cut can carry cheaply on hard formulas, and that still decides them? Any candidate must face the tripwire on unplanted threshold formulas and keep the XOR look-alike's lesson: a summary that forgets labels cannot support gluing.
