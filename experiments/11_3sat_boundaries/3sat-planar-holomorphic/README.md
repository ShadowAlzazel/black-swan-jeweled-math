# Planar tilings, signed costs and holomorphic dynamics

Black Swan Jeweled Math · Fang & Fox Lemma Office

[Open the offline lab](planar_holomorphic_lab.html). Toggle a boundary twist on the same triangulation, or iterate the ring's defect-polynomial ratio on the complex plane. The quadratic family has editable parameters and presets for a circle, a superattracting two-cycle and the Chebyshev example.

## Exact planar optimization

A signed NAE triangle is violated when its three literal values are equal. A satisfied triangle contributes one equal pair, and a violated triangle contributes three. Minimizing total equal-pair cost therefore minimizes the number of violated factors. Combine contributions for each variable pair before checking planarity. A constant pair cost can be absorbed into the objective's constant term.

The surviving planar graph may have many cycles. The solver finds faces whose locally preferred differences have odd XOR, pairs those faces using shortest paths and minimum-weight matching in the dual, and lifts the resulting edge differences to a vertex assignment. It checks the lifted assignment against the original objective. [Proof and solver interface](PLANAR.md) · [Barahona's planar Ising construction](https://doi.org/10.1088/0305-4470/15/10/028)

| Patch | Variables | NAE factors | Optimum satisfied before twist | Optimum after twist |
|---|---:|---:|---:|---:|
| Triangular grid | 28 | 42 | 42 | 41 |
| Penrose, depth 2 | 42 | 71 | 71 | 70 |
| Penrose, depth 4 | 232 | 421 | 421 | 420 |
| Penrose, depth 5 | 537 | 1,011 | 1,011 | 1,010 |

Each Penrose pair has equal coordinates and differs at one signed literal occurrence. The depth-five cases have 680 and 679 independent cycles in their respective active graphs. In another control, aggregating signed pair costs cancels 56 of 84 original pairs, leaving a forest with 256 assignments. [Patch generator and exact controls](PENROSE.md)

## Positive reweighting

Expanding the weighted sum of strict clause violations in spin coordinates gives cubic, pair, field and constant terms. For a proposed pair graph, including a fresh anchor for fields, cancellation of all disallowed terms gives linear equations in the positive clause weights. SciPy searches for candidates. Exact rational checks certify positivity and cancellation before the matching solver sees any objective.

The nonuniform control uses weights \(1,2,1\) to remove its cubic and a specified field. Unit weights fail those cancellation tests. The new objective reaches cost zero with a checked source witness. The eight-clause contradiction on three variables compiles to a constant positive cost. A triple whose cubic contributions all have the same sign supplies an exact obstruction to this positive reweighting rule. A general LP search miss gives UNKNOWN. [Reweighting proof and evidence](REWEIGHT.md)

## Dynamics from the defect polynomials

A frustrated edge in the ring violates exactly one of its two NAE factors. The XOR of ring defects selects the even or odd sector. The generating polynomials \(P_0,P_1\) give the rational map \(R=P_1/P_0\). With unit weights, a Cayley change of variables conjugates \(R\) to \(w\mapsto w^m\). With alternating \(1,\varphi\) weights, the conjugate is a finite Blaschke product with a provably expanding unit-circle boundary.

The same ratio map is constructed from both sectors on the fixed ring. The sector selection carries the feasibility question, which is answered here by the constant coefficient. This gives an exact comparison where the two sectors have opposite SAT answers and share the same holomorphic dynamics. [Derivation and orbit controls](DYNAMICS.md)

## Several parity equations

The closure solver handles binary clauses with a rank-\(r\) system of parity equations by enumerating unions of at most \(r\) implication closures. The proof gives a polynomial bound for fixed \(r\). On the transported Fano-plane fixture it proves UNSAT at rank eight, where the previous transport returned UNKNOWN. [Proof, complexity and controls](CLOSURES.md)

## Reproduce

The explorer loads offline without Python. To regenerate its result data, use Python 3.11 or newer and install the dependencies in `requirements.txt`. The closure replay uses the previous sibling directories `3sat-boundary-tilings` and `3sat-boundary-branching`.

```sh
python3 -m pip install -r requirements.txt
python3 -B run_planar.py --verify
python3 -B run_reweight.py --verify
python3 -B run_closure.py --verify
```

The planar replay checks 160 signed formulas against independent exhaustive optimization, all eight patch outcomes, two exact reweighted objectives, and the ring's unweighted coefficient identity on 174,720 assignments. The reweighting and closure replays cover additional exhaustive and seeded cases. Clear `--verify` to regenerate the saved outputs.

The matching guarantee applies to active planar signed pair objectives. The reweighting search requires a proposed support and can fail to certify it. Using this route for unrestricted 3SAT would require a polynomial construction that preserves both answers and can always produce a tractable objective.
