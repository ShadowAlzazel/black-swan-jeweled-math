"""
check_lab08.py -- checks of the claims made by web/08_arclength_jewels.html (2026-11-29).

The Experiment 08 package that the lab links to was not part of the upload that delivered the lab.
These checks were run on the lab itself when it was integrated:

  H1  the harmonic split: f_n = gamma - 2 H_n + H_{n(n+1)} and g_n = 1/(n(n+1)) - f_n are positive,
      sum f_n stays below 1/6, and f_n against its asymptotic form 1/(6 n^2) - 1/(6 n^3)
  H2  the recorded SAT walk embedded in the lab: one-bit steps, energies, the final witness,
      the embedding z = sum_i bit_i exp(2 pi i phi i) / n, and input length = flips / n
  H3  the mapped and joint arclengths stored with that walk, recomputed by adaptive quadrature

    python experiments/08_harmonic_arclength/check_lab08.py   ->  check_lab08.json
"""

from __future__ import annotations

import cmath
import json
import math
import re
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1] / "web" / "08_arclength_jewels.html"


def h1_harmonic(limit: int = 20000):
    mp.mp.dps = 40
    g = mp.euler
    min_f = min_g = mp.inf
    sum_f = sum_g = mp.mpf(0)
    worst_ratio = mp.mpf(0)          # max over n >= 10 of |f_n / (1/(6n^2) - 1/(6n^3)) - 1|
    below_bound = True               # f_n < 1/(6 n^2)
    Hn = mp.mpf(0)
    for n in range(1, limit + 1):
        Hn += mp.mpf(1) / n
        N = n * (n + 1)
        f = g - 2 * Hn + mp.harmonic(N)
        gap = mp.mpf(1) / N - f
        min_f, min_g = min(min_f, f * n * n), min(min_g, gap * N)
        sum_f += f
        sum_g += gap
        below_bound &= f < mp.mpf(1) / (6 * n * n)
        if n >= 10:
            worst_ratio = max(worst_ratio, abs(f / (mp.mpf(1) / (6 * n * n) - mp.mpf(1) / (6 * n ** 3)) - 1))
    tail = mp.mpf(1) / (6 * limit)   # sum over n > limit of 1/(6 n^2) is below 1/(6 limit)
    return {"n_checked": limit,
            "all_f_positive": bool(min_f > 0), "min_n2_f": float(min_f),
            "all_g_positive": bool(min_g > 0), "min_N_g": float(min_g),
            "f_below_1_over_6n2_for_all_checked_n": bool(below_bound),
            "partial_sum_f": float(sum_f), "partial_sum_g": float(sum_g),
            "partial_sums_total": float(sum_f + sum_g), "exact_total": float(mp.mpf(limit) / (limit + 1)),
            "sum_f_upper_estimate": float(sum_f + tail),
            "sum_f_below_one_sixth": bool(sum_f + tail < mp.mpf(1) / 6),
            "max_relative_gap_to_asymptotic_form_n_ge_10": float(worst_ratio)}


def lab_example():
    text = LAB.read_text()
    m = re.search(r"const EXAMPLE = (\{.*?\});\n", text, re.S)
    return json.loads(m.group(1))


def h2_walk(ex):
    n, clauses, states, energies = ex["n"], ex["clauses"], ex["states"], ex["energies"]
    viol = lambda s: sum(not any((l > 0) == bool(s >> (abs(l) - 1) & 1) for l in c) for c in clauses)
    one_bit = all(bin(a ^ b).count("1") == 1 for a, b in zip(states, states[1:]))
    energies_ok = all(viol(s) == e for s, e in zip(states, energies))
    phi = (1 + 5 ** 0.5) / 2
    best = None
    for offset in (0, 1):            # bit i of the state is variable i + 1; try both index conventions
        z = [sum(cmath.exp(2j * math.pi * phi * (i + offset)) for i in range(n) if s >> i & 1) / n for s in states]
        err = max(abs(complex(*p) - w) for p, w in zip(ex["points"], z))
        if best is None or err < best[1]:
            best = (offset, err)
    length = sum(abs(complex(*b) - complex(*a)) for a, b in zip(ex["points"], ex["points"][1:]))
    return {"flips": ex["flips"], "one_bit_steps": one_bit, "energies_match_clauses": energies_ok,
            "final_energy": energies[-1], "final_assignment_satisfies_all": viol(states[-1]) == 0,
            "embedding_index_offset": best[0], "embedding_max_error": best[1],
            "input_length": length, "flips_over_n": ex["flips"] / n,
            "input_length_equals_flips_over_n": abs(length - ex["flips"] / n) < 1e-12}


def h3_lengths(ex):
    maps = {"exponential": (mp.exp, mp.exp), "square": (lambda z: z * z, lambda z: 2 * z),
            "mobius": (lambda z: (z - mp.mpf("0.3")) / (1 - mp.mpf("0.3") * z), lambda z: mp.mpf("0.91") / (1 - mp.mpf("0.3") * z) ** 2),
            "identity": (lambda z: z, lambda z: mp.mpf(1))}
    mp.mp.dps = 30
    pts = [mp.mpc(*p) for p in ex["points"]]
    out = {}
    for name, (f, d) in maps.items():
        mapped = joint = mp.mpf(0)
        for a, b in zip(pts, pts[1:]):
            L = abs(b - a)
            if L == 0:
                continue
            mapped += L * mp.quad(lambda t: abs(d(a + (b - a) * t)), [0, 1])
            joint += L * mp.quad(lambda t: mp.sqrt(1 + abs(d(a + (b - a) * t)) ** 2), [0, 1])
        stored = ex["geometry"]["maps"][name]
        out[name] = {"mapped_length": float(mapped), "stored": stored["mapped_length"],
                     "joint_length_R4": float(joint), "stored_joint": stored["graph_R4_length"],
                     "max_abs_difference": float(max(abs(mapped - stored["mapped_length"]), abs(joint - stored["graph_R4_length"])))}
    return out


def main():
    ex = lab_example()
    out = {"H1_harmonic_split": h1_harmonic(), "H2_recorded_walk": h2_walk(ex), "H3_arclengths": h3_lengths(ex)}
    (HERE / "check_lab08.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
