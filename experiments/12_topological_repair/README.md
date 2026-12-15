# Experiment 12 — Winding, spectra and parity repair

Experiment 11 asked what a 3SAT cut must carry. Experiment 12 follows the parity part of that answer in two directions. One goes up into topology: on a torus, local face checks are not enough, and two winding checks have to be added back. The other turns the parity rows into a repair problem: choose the cheapest set of repairs that fixes a given set of odd checks, and let a tree of cuts organize the search.

The packages come from the Fang & Fox Lemma Office. Each opens with "Black Swan Jeweled Math · Fang & Fox Lemma Office". They are kept byte for byte, with their folder names, because they import their siblings. This report, `integration_checks.py` and `integration_checks.json` were added when the experiment was integrated (2026-12-15).

Open [the topological transfer lab](3sat-topological-transfer/topological_transfer_lab.html), which runs offline. It is card 12 on the [lab index](../../web/index.html).

## The three folders

| Folder | Its question | Exact results, as delivered | State here |
| --- | --- | --- | --- |
| [Topological transfer](3sat-topological-transfer/README.md) | What do local checks miss on a torus, and what do transfer spectra see? | On a 60 × 5 torus all 300 face checks pass, yet the four winding sectors cost 65, 5, 60 and 0. Four Kac–Ward determinants give the full cost distribution of a 6 × 5 torus: all 2³⁰ assignments, minimum 11, 4,980 minimizers. The plastic constant, the golden ratio and the silver ratio come from three transfer operators, and the cyclic trace zeros lie on the imaginary axis. A positive reweighting can force a K_n interaction graph, so genus at least ⌈(n − 3)(n − 4)/12⌉. | Complete. Every replay passes. |
| [Tree discovery](3sat-tree-discovery/README.md) | Can the solver find its own tree of cuts from scrambled input? | Gaussian elimination recovers independent blocks exactly. Inside a block the tree is heuristic: optimal width on 99 of 120 small inputs and one bit over on 21. 570 comparisons with exhaustive repair costs agree. Grouping duplicated check rows recovers a hidden graph and solves at width zero. | Recorded data and the width oracle check out. The main replay cannot run, because it imports the audit stage's code. |
| [Transformation audit](3sat-transformation-audit/README.md) | Where does each transformation work and where does it fail? | A hybrid repair solver costs 2^(max live dimension) · poly(L) for a given repair order. The live dimension has a closed formula. Paths on a forest recode to pairs. The Fano matroid cannot be recoded to pairs. Four-check repairs already encode exact cover. Strict 3SAT goes through signed NAE to a repair instance, with witnesses. [Failure ledger](3sat-transformation-audit/FAILURE_CASES.md) · [Prior art](3sat-transformation-audit/PRIOR_ART.md) | **Incomplete.** Only the README, the failure ledger, the prior-art review and the figure arrived. |

### What the audit stage still needs

The audit README links seven files that were not delivered, and the tree-discovery package imports two of them:

* `mixed_repair.py`: the hybrid solver. `repair_tree.py` imports `add_vector`, `reduce_vector`, `set_bits` and `solve_repair` from it.
* `nae_repair.py`: the cycle compiler from signed NAE. `repair_tree.py` imports `compile_cycles` from it.
* `REPAIR_THEORY.md`: the proof of the live-dimension formula and of the exact-cover reduction.
* `TREE_BOUNDARY.md`: the forest boundary map and its proof.
* `run_repair.py`, `run_tree.py`, `plot_audit.py`: the replays and the figure.
* Its `requirements.txt` and, if there is one, its `NEW_FILES.json`.

The simplest fix is the whole `fang-and-fox-transformation-audit-new-only.zip` (or whatever the archive is called), extracted the same way as the others. Nothing here was rebuilt or guessed in place of these files.

## Did anything overstep?

No claim crosses the tripwire. All three folders say plainly that the general compiler is open. Every polynomial bound holds for a supplied structure: a flat embedding of fixed genus, a repair order whose live dimension is O(log L), or a tree certificate. Two framings are worth reading with care:

* The prior-art review opens by calling "a deterministic algorithm for unrestricted 3SAT" in polynomial time the project's "proof obligation", and two READMEs say what "a sufficient theorem for P = NP along this route" would need. Those are conditional statements and nothing claims to meet them. Read them as a map of what is missing, not as progress toward a proof. The tripwire runs below show that, on hard formulas, the route's key quantities grow linearly in n.
* The prior-art review marks research priority as unverified for its own derivations. That flag is correct: the Perrin and imaginary-zero statements follow from Burnham and Erey's 2025 real-rootedness theorem by a substitution, the two-circle Kac–Ward locus is Fisher's, and the live dimension is the trellis state dimension of coding theory when the charge map is the identity.

## What is known and what is useful

Condensed from the packages' own prior-art review:

* **Known**: surface Kac–Ward formulas with 4^g spin structures (Cimasoni), planar Ising by matching (Barahona), planar NAE-3SAT in polynomial time (Moret), Perrin counts as maximal independent sets of a cycle (Füredi, via Marichal), real-rootedness of the cycle's maximal matching polynomial (Burnham–Erey 2025), Fisher's two circles, graphic-matroid recognition (Bixby–Cunningham), trellis state dimension (Forney), and minimum-weight syndrome decoding as NP-hard (Berlekamp–McEliece–van Tilborg).
* **Useful.**
  * A torus needs exactly two extra checks, the winding parities, and the 60 × 5 fixture shows how much they cost: 65 repairs when every face is already fine (**proven** for the fixture).
  * An exact counting route on a supplied flat torus. It is polynomial in the input when costs are polynomially bounded, and it fails in the right places: genus grows the sector count as 4^g (**proven**, classical with an implementation here).
  * A clean negative pair: the Fano matroid cannot become pair repairs, and four-check repairs already carry exact cover. Linear feasibility plus connectivity do not make the budget question easy (**proven**).
  * The block decomposition of a scrambled repair instance is exact. The tree inside a block is heuristic (**proven** and **observed**).

## Reproduce

Python 3.10 or newer. The topological package needs NumPy, and Matplotlib only to redraw its figure.

```sh
cd experiments/12_topological_repair/3sat-topological-transfer
python3 -B run_torus.py --verify
python3 -B run_kw.py --verify
python3 -B run_explorer.py --verify
python3 -B geometry_limits.py
python3 -B plot_modes.py

cd ../3sat-tree-discovery
python3 -B width_oracle.py
python3 -B run_discovery.py --verify     # needs ../3sat-transformation-audit/mixed_repair.py and nae_repair.py
```

Then, from the repository root:

```sh
python experiments/12_topological_repair/integration_checks.py
```

It needs NumPy and took under two minutes here.

Sibling links in the delivered Markdown point to `../3sat-boundary-branching/`, `../3sat-boundary-tilings/`, `../3sat-affine-boundary/` and `../3sat-planar-holomorphic/`. Those folders are Experiment 11's and live in [`../11_3sat_boundaries/`](../11_3sat_boundaries/README.md), so those links do not resolve from here.

## Integration checks (2026-12-15)

* **Reproduction.** In a clean copy of the import commit, all three `--verify` replays of the topological package pass in seconds, `geometry_limits.py` runs, and the folder is left unchanged. Run without `--verify`, the replays regenerate `torus_results.json`, `kw_results.json`, `explorer_results.json` and the lab byte for byte. The redrawn figure differs from the delivered one only in text rendering. All 20 files in the package's `NEW_FILES.json` match their sizes and hashes. In the tree package, `width_oracle.py` passes its 100-case self-check. `run_discovery.py --verify` stops at `ModuleNotFoundError: mixed_repair`.
* **Browser rendering.** In Chromium at 1200 px and 390 px, the topological lab renders every enabled control setting (all options of its six menus and both ends of its sliders), with no console errors, no horizontal overflow, no NaN and no network requests.
* **Independent checks.** `integration_checks.py` writes `integration_checks.json`, and every check passes.
  * **K1, the Kac–Ward distribution.** A row transfer matrix with polynomial entries recounts the 6 × 5 torus with both seams twisted. It uses no determinants and no modular arithmetic. It gives all 2³⁰ assignments, 23 distinct costs, minimum 11 and 4,980 minimizers, equal to `kw_results.json` term by term. The transfer agrees with brute force on four small tori first.
  * **K2, the winding sectors.** A column min-plus transfer written here gives 65, 5, 60, 0 on the 60 × 5 torus and the formula's values on the weighted 63 × 5 one. Both match the README and `torus_results.json`. It agrees with brute force in all four sectors of three small random tori.
  * **K3, the constants.** Brute force over maximal independent sets of the cycle C_L gives the Perrin numbers, and their gap polynomial equals the trace of the 2-or-3 transfer for L = 3 to 20. The nonzero trace zeros are imaginary and simple for L = 5 to 40 (largest real part about 10⁻¹⁵, smallest separation 0.16; **observed**, numerically). The plastic constant is 1.3247179572…. In exact arithmetic over ℚ(√2), √2 − 1 = 1/(1 + √2), the map 2x/(1 − x²) sends it to 1, and it lies on the circle |x + 1| = √2.
  * **K4, the tree package.** The recorded data is internally consistent: 99 + 21 = 120 oracle inputs, 570 = 3 × 190 comparisons, and a SAT/UNSAT pair with one violated factor in the UNSAT one. These numbers cannot be regenerated until the audit code arrives.
* **The compiler written for T1.** The audit's cycle compiler was not delivered, so T1 uses a short one written here from the README's description. It aggregates the NAE triangles into signed pair costs, takes a BFS spanning forest, and makes one check per fundamental cycle. On the package's own two 3SAT controls it reproduces the recorded column count (30 and 32), check count (20 and 21), heavy-column count (10 and 11) and heavy rank (9). Its full-plan width is lower (5 and 3 against 7), because it picks a different spanning forest.

## The P = NP tripwire

The audit's route would need a compiler that, on every 3SAT input, produces a repair instance whose live dimension is O(log L). The Kac–Ward route would need an embedding of bounded genus. T1 and T2 measure both quantities on unplanted random 3-SAT at α = 4.26, using Black Swan's generator (`formulas.random_3sat`). There are three formulas per size, put through Experiment 11's shared-anchor NAE reduction and the compiler above. The tree comes from the package's own `discover_tree`, and the width is the audit's rank formula for each cut.

| n | clauses | cycle checks | best peak live dimension (full or deferred) | genus lower bound (Euler) |
| ---: | ---: | --- | --- | --- |
| 8 | 34 | 110, 110, 112 | 11, 9, 10 | 5, 5, 6 |
| 10 | 43 | 146, 145, 143 | 12, 12, 12 | 8, 7, 7 |
| 15 | 64 | 219, 224, 225 | 17, 16, 17 | 11, 12, 12 |
| 20 | 85 | 310, 297, 311 | 22, 22, 24 | 18, 15, 18 |
| 30 | 128 | 474, 464, 452 | 34, 32, 35 | 27, 26, 24 |
| 40 | 170 | 640, 629, 630 | 43, 44, 45 | 38, 36, 36 |
| 50 | 213 | 803, 799, 797 | 56, 54, 58 | 47, 46, 46 |
| 60 | 256 | 960, 961, 955 | 67, 70, 64 | 56, 56, 55 |

The peak live dimension grows by about 1.10 per variable, so the table method needs about 2^(1.1 n) states. The genus bound grows by about 0.98 per variable, so a Kac–Ward count would need at least 4^g ≈ 2^(1.95 n) sectors (**observed**). The deferred plan is always worse here, 41 to 315, because each closing edge's singleton column puts the full heavy rank at the root. The audit README predicts exactly this.

**Verdict: the tripwire does not fire.** How far this was checked, against the five checks in CLAUDE.md:

1. **Controls.** None needed to clear the methods: neither looks fast on 3-SAT.
2. **Look-alike.** Not applicable. Both methods are exact algebraic or geometric solvers that only promise speed on their named class.
3. **Scaling.** Fitted on unplanted threshold formulas from n = 8 to 60. Both quantities grow linearly in n, so the work grows exponentially.
4. **Certificates.** The methods were not asked to decide these formulas. Only their structural parameters were measured, and those set the cost.
5. **Literature.** Minimum-weight syndrome decoding is NP-hard. A random graph with linearly many edges has genus linear in its edges. Both predict what we see.

## Connections to earlier experiments

* The winding checks are Experiment 11's lesson on a surface: local checks pass while a global parity fails, like the odd tetrahedron's equal Gram matrix.
* The Fibonacci, plastic and silver transfers sit beside Experiment 10's golden seam rule and the F(h + 2) grid cut. Fixed-width transfer operators give exact constants, and the width is where the cost lives.
* The audit's live dimension is the repair-world version of Experiment 10's frontier and Experiment 05's contraction width. All three are near-linear in n on threshold formulas.

## Next question

**Open:** the audit's sufficient condition asks for a compiler whose live dimension is O(log L) on every input. On threshold formulas the cycle compiler gives about 1.1 n. Can a different basis, a smarter forest, or eliminating variables first lower this to o(n) on any natural hard family? If so, does the drop survive the XOR look-alike and the tripwire?
