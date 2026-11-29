# Experiment 10 — Boundaries, shadows, and realizability

Fang & Fox's [Seams and shadows](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/7702293d32f46f7edfe7c1bd4a0141ae105f972a/results/methods/index.html) suggested two concrete experiments: retain exact information on a boundary while forgetting its interior, and check which compressed Fourier signatures correspond to actual objects. This experiment implements both on small, independently checkable instances.

Open [the offline lab](../../web/10_boundaries_shadows_lab.html). Its boundary graph, state-count traces, shadow census, and gluing example are embedded. The delivered ZIP contains only new files under this experiment, `web/`, and `images/`; existing repository files and earlier experiments are not replaced.

## Reproduce and install

Copy the ZIP's paths into the repository root, then run:

```sh
python experiments/10_boundaries_shadows/boundary_dp.py
python experiments/10_boundaries_shadows/shadow_census.py
python experiments/10_boundaries_shadows/seam_algebra.py
python experiments/10_boundaries_shadows/audit_experiment.py
python experiments/10_boundaries_shadows/build_lab.py
node experiments/10_boundaries_shadows/validate_lab.js
```

The core algorithms use Python's standard library. The boundary dataset uses `experiments/03_golden_sweep/tiling_templates.json` for its four hat/pinwheel cases. If that optional saved file is absent, those four cases are omitted and the recorded instance count changes. It is present in public GitHub base `b03469cb79256a349502c37020969ecf7de699ea`. Neither Experiment 08 nor 09 is required. Plotting optionally uses Matplotlib: `python experiments/10_boundaries_shadows/plot_boundaries.py`.

The HTML opens directly without Python or a server. Existing navigation is unchanged; open the new HTML by filename. `NEW_FILES.json` records hashes and dependencies for the new-only package.

## 1. Count the interior; retain the labelled boundary

Consider a fixed order of Boolean variables. After processing some variables, the **frontier** consists of processed variables that still appear in clauses involving unprocessed variables. The exact message is a table

    T(b) = number of processed assignments consistent with all closed clauses
           and with the labelled frontier assignment b.

The update assigns the next variable, checks every clause whose final variable has just entered, discards impossible extensions, and sums counts only when their remaining frontier assignments agree. One complete partial witness is retained for each key.

**Proven invariant.** Every future clause can inspect the processed past only through the frontier. Therefore two partial assignments with the same labelled frontier can be merged by adding their counts. Induction over the variable order shows that the final scalar is exactly #SAT. A positive final count supplies a directly checked witness; zero supplies UNSAT after complete case analysis.

This is standard frontier dynamic programming / exact tensor contraction, implemented here explicitly. It is not a new polynomial algorithm for arbitrary SAT. For frontier size b there are at most 2^b keys. A small frontier can make a large structured formula tractable; an arbitrary formula or ordering need not have one. The frontier is a linear-order vertex-separation/pathwidth-style interface, **not** induced elimination width or treewidth.

The implementation imposes a 4096-key cap. Attempting a new key beyond the cap returns **UNKNOWN**, with no partial count and no witness. The incomplete table is discarded. A capped trace entry is marked accordingly and is excluded from the lab's exact-prefix visualisation.

Counts are Python integers. The output records transitions, clause/literal checks, integer additions, and the largest count bit length. These are named work counters, not wall-clock time or unit-cost arbitrary-precision arithmetic. Preprocessing and other overheads also have costs.

### The same formula, different boundaries

The dataset contains 26 formulas: 15 planted local strip formulas, six unplanted random 3-SAT formulas, four local formulas on actual hat/pinwheel patches, and an explicit three-variable UNSAT control. Three orders per formula give **78 runs**: **49 SAT, nine UNSAT, 20 UNKNOWN** (**observed**).

| Same formula | Order | Maximum planned frontier | Peak stored keys | Exact solution count |
| --- | --- | ---: | ---: | --- |
| 4 by 8 strip, 32 variables | Row-major | 4 | 16 | 18,433,336 |
| 4 by 8 strip, 32 variables | Column-major | 8 | 256 | 18,433,336 |
| 4 by 8 strip, 32 variables | Seeded shuffle | 18 | 4096 | UNKNOWN |
| 4 by 16 strip, 64 variables | Row-major | 4 | 16 | 177,255,979,429,895 |

For UNKNOWN rows, the stored cap-sized table is incomplete, and the planned maximum frontier can occur after interruption. It must not be described as a completed exact message. The 128-variable width-eight strip also completes in row order with at most 256 keys, counting 517,543,690,761,400,270,032,654,187 solutions; the maximum integer count needs 89 bits.

The strip clauses are deliberately local and planted. These results demonstrate bounded-frontier counting, not polynomial scaling on unrestricted random threshold SAT. With width fixed, increasing strip length grows the interior while keeping the interface small. Rotating the processing order can expose a much larger interface. Hat/pinwheel coordinates choose an order; clause logic, not a geometric outline, determines the true frontier.

## 2. What cannot be forgotten

Two possible left-side messages on one boundary bit are

| Boundary bit b | Left A | Left B | Fixed right |
| --- | ---: | ---: | ---: |
| 0 | 1 | 0 | 1 |
| 1 | 0 | 1 | 0 |

Both left messages have total one and the same sorted histogram. Their Fourier power spectra also agree. Yet gluing means

    Z = sum_b Left(b) Right(b),

so the two outcomes are one and zero. This is an exact counterexample to using a total, unlabelled histogram, or Fourier power alone as a replacement for arbitrary boundary messages (**proven by the displayed calculation**). Retaining all labelled entries, or equivalently enough exact phase information to recover them, avoids that loss.

This does not contradict Fuglede's use of shadows: exponential spectrality is a special translation-invariant property for which size and shadow suffice. Attaching a fixed labelled right-hand constraint is a different operation. A sufficient invariant for one property need not support arbitrary composition.

## 3. Cyclotomic shadows: a compressed signature still needs an object

For a nonempty subset A of the cyclic group Z_N, define

    A(X) = sum_(a in A) X^a,
    S_A = {d>1: d divides N and Phi_d(X) divides A(X)}.

The shadow records the orders of roots of unity at which the mask polynomial vanishes. Rational/integer coefficients make primitive roots of the same order Galois conjugates, so these zero decisions can be made by exact integer polynomial division. No floating-point zero threshold is used.

The census enumerates every nonempty subset by Gray code. Polynomial remainders update by adding or subtracting the monomial for the flipped bit. A proposed pair (size, shadow) is **realized** only when an actual 0/1 subset has exactly that signature.

### Cheap necessary filters

The following tests can reject a signature, but passing them is not a realization certificate:

1. **Prime-power divisibility.** The product of the primes corresponding to every prime-power order in the shadow divides |A|. Distinct monic cyclotomic factors divide A(X); evaluating their product at 1 gives this integer condition (**proven**).
2. **Finite Fourier uncertainty.** If k=|A| and the Fourier support has size s, then ks>=N. Indeed Parseval gives sum|Ahat|^2=Nk, while each |Ahat|<=k, so Nk<=sk^2. Exact shadow S gives s=N-sum_(d in S) phi(d) (**proven**).
3. **Fibre support.** Write N=p^a M, p not dividing M. If p^j is absent from the shadow but p^j d is present for every nontrivial divisor d of M, then k>=M (**proven**, explanation below).
4. **Complements and the full set.** A proper nonempty subset and its complement have the same nontrivial Fourier zeros, so both obey these necessary bounds. The full group has its unique complete shadow (**proven**).

For the fibre bound, use the Chinese-remainder product Z_(p^a) by Z_M. Fix a character epsilon of order p^j on the first factor and let h(x) be the epsilon-weighted count on the fibre over x in Z_M. The stated zeros kill every nontrivial Fourier coefficient of h, so h is constant. The missing p^j coefficient says this constant is nonzero. Every fibre must therefore meet A, giving at least M points. This is the small exact filter inspired by Fang & Fox's argument.

### Full finite ground truth

| Group | Nonempty subsets enumerated | Proposed size/shadow pairs | Necessary-filter survivors | Realized pairs |
| --- | ---: | ---: | ---: | ---: |
| Z_8 | 255 | 64 | 20 | 16 |
| Z_12 | 4095 | 384 | 91 | 57 |
| Z_16 | 65535 | 256 | 66 | 57 |

All **69,885 subsets** were enumerated to establish this ground truth (**observed**, exact integer computations). The cheap filters reject 527 proposed pairs and exclude no realized pair. Of the 177 survivors, 47 remain unrealizable. This code deliberately pays the 2^N enumeration cost to validate the compressed cases; it is not a faster reimplementation of the Z_180 pipeline.

Two useful surviving false cases:

* **Z_12, k=3, exact shadow {6}.** All sixteen size-three sets having the required order-six zero also have order three in their shadow. Thus the proposed *exact* signature is unrealizable.
* **Z_8, k=2, empty shadow.** All twenty-eight pairs have some nonempty shadow, but no single extra order is shared by all of them. The incompatibility is disjunctive, so searching only for one forced divisor would miss it.

The cell explanations in the output are computed **after exhaustive enumeration**. They are not retroactively counted as cheap pre-filters, and a later general theorem would require its own proof.

### Spectra and translation tilings

For each realized shadow, form the graph on Z_N joining x and y when N/gcd(x-y,N) lies in S. A clique of size k indexes k pairwise orthogonal exponentials on A. No clique can exceed k, since these are orthogonal nonzero vectors in C^A. Hence A is spectral exactly when its graph's maximum clique has size k (**proven**).

The code independently tests translation tiling by exact-cover search on translated copies of A. These two tests agree on all 69,885 subsets of the selected known small groups (**observed**). Maximum-clique search, exact cover, and full subset enumeration remain exponential in general. This is a control of our code, not a new Fuglede result. The Z_180 census is not rerun here.

## 4. Where the golden ratio comes from in the seam model

`seam_algebra.py` takes the explicitly proposed symbolic rule

    a -> bcb, b -> abc, c -> bcbabcb, d -> adc.

The three-arc row-count matrix is

    [0 2 1]
    [1 1 1]
    [1 4 2].

Its characteristic polynomial is (q+1)(q^2-4q-1). Its dominant root is 2+sqrt(5)=phi^3 (**proven algebra for this given matrix**). The bulk matrix [[7,1],[6,1]] has polynomial q^2-8q+1 and dominant root 4+sqrt(15).

Combining constant, bulk, and Fibonacci boundary modes gives

    (q-1)(q^2-8q+1)(q^2-4q-1)
      = q^5-13q^4+44q^3-28q^2-5q+1.

This explains the conditional order-five recurrence coefficients. The script checks arc-length formulas through thirteen symbolic levels, with exact integer arithmetic. The independent audit also uses literal word substitution at small levels.

The geometric premise remains separate: Fang & Fox reports this boundary rule and the four seam forms at finite observed levels, with an all-level seam/gluing argument still missing in its approach. This experiment does not prove the rule for all Spectre supertiles, adopt another group's unrefereed proof, or use that premise to justify the CNF or shadow algorithms.

## Verification and limits

The independent audit includes 103 truth-table CNFs under three orders (309 complete checks and 309 cap checks), all 78 saved boundary runs, exact polynomial checks using an independent Newton/Ramanujan construction, 5383 direct subset-shadow checks, all 527 filter certificates, brute maximum-clique controls, a second translation-cover solver, characteristic-polynomial tests, and the labelled gluing collision. The N=8 and N=12 direct polynomial references are exhaustive; N=16 direct-reference checks are seeded, while the main engine still enumerates all N=16 subsets.

The actual inline JavaScript passes 80 completed-prefix controls, all 704 shadow cells, four gluing products, source-data consistency, finite SVG-coordinate checks, and explicit exclusion of capped partial tables. Large counts are embedded as decimal strings. These are functional checks in a minimal Node DOM fixture. Browser rendering and CSS layout were unavailable, so no browser-layout verification is claimed. The PNG is a mathematical data figure, not a browser screenshot.

The new files and results do not alter earlier experiments. All ideas are independently implemented; no external Fang & Fox source code or uploaded worldbuilding documents are redistributed. Finite code checks are labelled **observed**; the short arguments above state their assumptions. No general polynomial SAT bound, P=NP result, or new all-order Fuglede/Spectre theorem follows.

## Next question

**Open:** can stronger exact boundary equivalences or small algebraic certificates reduce interface work on independently chosen difficult formulas, at matched total cost? Any proposed state merge must preserve every future continuation it claims to support. A useful merge needs a correctness argument and an efficient construction; equal scalar energies, histograms, or Fourier magnitudes do not supply one by themselves.

Sources and context:

* Fang & Fox, [Spectre journey](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/7702293d32f46f7edfe7c1bd4a0141ae105f972a/results/spectre/JOURNEY.md), proposed seam forms and boundary substitution, observed/proven distinctions.
* Fang & Fox, [Fuglede journey](https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/7702293d32f46f7edfe7c1bd4a0141ae105f972a/results/fuglede-dim1/JOURNEY.md), exact shadows, realizability and fibre/coset arguments.
* Markov and Shi, [Simulating quantum computation by contracting tensor networks](https://arxiv.org/abs/quant-ph/0511069), SIAM J. Comput. 38 (2008): classical context for exponential dependence on graph width. Its treewidth setting and this experiment's linear frontier parameter should not be conflated.

## Integration checks (2026-11-29)

This section was added when the package was merged into the repository. The sections above are as delivered.

* **Reproduction.** In a clean copy of the repository at `884a9f3`, all six scripts ran in about three seconds. Every result file, `web_checks.json` and the lab came out byte-identical.
* **Browser rendering**, which the package could not test. In Chromium at 1200 px and 390 px, all 13 control settings render with no console errors, no horizontal overflow and no NaN.
* **Independent checks.** `integration_checks.py` writes `integration_checks.json`, and every check passes.
  * **B1.** Each formula was recounted by Experiment 05's exact contraction, which uses a different elimination order, modular arithmetic and Chinese remaindering. Every completed boundary count agrees, up to 517,543,690,761,400,270,032,654,187 solutions on the 128-variable strip. All 49 recorded witnesses satisfy their clauses, and Experiment 06's DPLL confirms the three UNSAT formulas. Every formula was completed by at least one of its three orders.
  * **B2, frontier against elimination width** (**observed**). On long strips the row sweep beats Experiment 05's elimination heuristic: frontier 8 against width 13 at 128 variables, and 6 against 9 at 96. On the hat and pinwheel patches it is the other way round: the heuristic reaches 5–10 where the coordinate sweeps reach 7–13. On every strip and patch a random order gives the largest frontier, ties aside, up to 71. The two parameters are different (pathwidth-like and treewidth-like), and both conventions can differ by one; the gaps above are larger than that.
  * **S1.** The shadow census was rebuilt from discrete Fourier transforms instead of polynomial division, testing zeros with a 10⁻⁹ threshold. It gives 16, 57 and 57 realized pairs for ℤ₈, ℤ₁₂ and ℤ₁₆, as recorded.
  * **S2.** Spectrality (maximum clique of the shadow graph) and translation tiling (exact cover) were tested with separate code on all 255 subsets of ℤ₈, all 4,095 of ℤ₁₂ and 3,000 seeded subsets of ℤ₁₆. They agree on every one: 59, 284 and 39 sets are both spectral and tiles.
  * **S3.** In ℤ₁₂, all 16 three-element sets with the order-6 zero also have the order-3 zero. In ℤ₈, none of the 28 pairs has an empty shadow, and no order is shared by all of them. The prime-power and uncertainty filters reject no realized pair.
  * **A1.** Exact characteristic polynomials (Faddeev–LeVerrier) give (q + 1)(q² − 4q − 1) and q² − 8q + 1, and the product with q − 1 is q⁵ − 13q⁴ + 44q³ − 28q² − 5q + 1. Reversed, that is Fang & Fox's denominator (1 − x)(1 − 8x + x²)(1 − 4x − x²). The dominant arc root is 2 + √5 = φ³.
  * **G1.** The two left messages agree in total, histogram and power spectrum, and glue to 1 and 0.
* **Connections to earlier experiments.**
  * The frontier table is Experiment 05's exact contraction with a linear order. Experiment 05's widths decide when it is cheap, and the R1 warning applies: random threshold formulas have width about 0.69 n.
  * The gluing collision is the boundary form of a lesson seen twice before. Experiment 09's crystals showed that equal variance hides structure, and Experiment 07 found that a full-rank XOR system has the energy histogram of independent coins. Summaries that forget labels cannot support composition.
