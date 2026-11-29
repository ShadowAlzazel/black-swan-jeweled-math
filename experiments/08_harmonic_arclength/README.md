# Experiment 08 — Harmonic arclength: the lab, and checks run on it

The lab [`web/08_arclength_jewels.html`](../../web/08_arclength_jewels.html) arrived on 2026-11-29 on its own. It links here for "methods, exact examples, numerical checks, and source notes", but the Experiment 08 package itself was not part of that upload. Until the package arrives, this page records what the lab shows and the checks run on it when it was integrated. Tags as elsewhere: **proven**, **open**, **observed**.

## What the lab shows

The lab draws a path in the complex plane, its image under a map w = f(z), and the computation the path stands for. Its point is that arclength is not work.

* **A Gray-code walk** visits 2^k distinct assignments with 2^k − 1 one-bit flips. Yet at coordinates t/(t + 1), its states fit in a segment of length 1 − 2^(−k) (**proven**).
* **Folding.** Squaring or exponentiating can make the endpoint images coincide while the path keeps a positive length (**proven**).
* **A recorded search walk** on a 12-variable planted formula is embedded as z = Σ_i x_i e^(2πiφi)/n. Each flip moves z by exactly 1/n, so the input length is flips/n under every display map (**proven** for this embedding).
* **The harmonic split.** Each interval of length 1/(n(n + 1)) splits into f_n = γ − 2H_n + H_(n(n+1)) and g_n = 1/(n(n + 1)) − f_n.

This is Experiment 04's slice lesson seen from another side: a short or folded path can stand for an exponential amount of computation.

## Checks

`check_lab08.py` writes `check_lab08.json`.

* **H1, the harmonic split.**
  * Σ (f_n + g_n) = Σ 1/(n(n + 1)) telescopes to 1 (**proven**).
  * From H_m = ln m + γ + 1/(2m) − 1/(12m²) + O(m⁻⁴), f_n = 1/(6n²) − 1/(6n³) + O(n⁻⁴) (**proven**). For n ≥ 10 the first two terms are within 0.92% (**observed**).
  * In 40-digit arithmetic for n ≤ 20,000, every f_n and g_n is positive, every f_n is below 1/(6n²), and the partial sum of the f_n is 0.15976 (**observed**). The remaining terms add less than 1/(6 · 20,000), so Σ f_n < 0.15977 < 1/6, as the lab states.
  * The universal gap bounds come from the pull request the lab cites, which was not checked from here.
* **H2, the recorded walk** (**observed**).
  * Each of its 35 steps flips one bit, every recorded energy matches the formula, and the final assignment satisfies every clause.
  * The embedding reproduces the stored points exactly, with bit i weighted by e^(2πiφi). The input length is 35/12, which is flips/n.
* **H3, arclengths** (**observed**). The stored mapped and joint (ℝ⁴) lengths agree with adaptive quadrature to within 2 × 10⁻¹² for the identity, exponential, squaring and Möbius maps.
* **Browser** (**observed**). In Chromium at 1200 px and 390 px, all 15 control settings render with no console errors, no horizontal overflow and no NaN.

As the lab itself says, none of this gives a P = NP algorithm or a lower bound for SAT.
