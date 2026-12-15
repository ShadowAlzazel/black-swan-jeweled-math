# Topological transfer and holomorphic spectra

Black Swan Jeweled Math · Fang & Fox Lemma Office

[Open the interactive lab](topological_transfer_lab.html) to rotate a torus, switch winding sectors, and trace the exchange of eigenvalues around branch points. The winding view uses exact optima. The eigenvalue paths and the plotted positions of the polynomial zeros are numerical illustrations of the accompanying proofs.

## Local checks and global winding

On a toroidal tiling, every face can have XOR zero while the edge differences still fail to lift to periodic vertex labels. The two additional checks are the parities along a horizontal and a vertical winding loop. Together with the face checks they suffice. The \(60\times5\) fixture passes all 300 face checks and has preferred winding \(11\). All 60 vertical loops and all five horizontal loops require a repair in sector \(00\). The exact minimum costs in the four sectors are

| Target winding | \(00\) | \(01\) | \(10\) | \(11\) |
|---|---:|---:|---:|---:|
| Cost | 65 | 5 | 60 | 0 |

The exact min-plus transfer reconstructs the corresponding edge differences and vertex labels with the chosen twists. Its dependence on strip width is exponential. The implementation and independent controls also cover triangular sheets, including exact 65-variable SAT and UNSAT instances. [Winding proof and replay](TORUS.md)

## Four determinants for the complete cost distribution

A second method uses Cimasoni's surface Kac–Ward formula. A signed pair objective on a flat square or triangular torus gives four determinant polynomials, one per spin structure. Take their formal square roots with constant term \(+1\) at the uniform-weight point. Their signed combination recovers the exact number of assignments at each cost, with modular interpolation and CRT. On a \(6\times5\) fixture it counts all \(2^{30}\) assignments by cost, finds a minimum of 11, and counts 4,980 minimizers.

This method has polynomial bit cost on the supplied flat embedding when the cost polynomial degree is polynomially bounded, as it is for the signed NAE objective. The implementation has a fixed modular backend limit. The two solvers agree independently in all four sectors of both nonsquare test lattices. [Exact arithmetic and complexity](KW_NOTES.md) · [Cimasoni's surface formula](https://arxiv.org/abs/1004.3158)

## Three constants from three transfer operators

| Constant or phase | Exact setting | Holomorphic behavior |
|---|---|---|
| \(\varphi\) and \(e^{\pm i\pi/3}\) | Two-state Fibonacci transfer at activities \(1\) and \(-1\) | The eigenvalue sheets exchange around \(-1/4\). The trace zeros lie below it on the real axis. |
| Plastic constant \(1.324717957\ldots\) | Three-state transfer for lengths 2 and 3 at activity \(1\) | Two real branch points exchange different pairs of subdominant eigenvalues. Every finite trace zero is simple and on the imaginary axis. |
| Silver ratio \(1+\sqrt2\) | Homogeneous square-torus Kac–Ward turn block at zero momentum | Its inverse lies on the mode-zero circles and follows the exact orbit \(\sqrt2-1\to1\to\infty\to0\) under \(x\mapsto 2x/(1-x^2)\). |

![Trace zeros and branch values for the two cyclic transfers and the two Kac–Ward mode-zero circles](spectral_geometries.png)

The cubic eigenvalue equation is \(\lambda^3-\lambda-z=0\). Its largest real root at \(z=1\) is the plastic constant. A sign-change argument in the angle between its dominant eigenvalues proves the full finite zero statement for every cycle length. A separate Fourier calculation shows that the individual square-torus determinant block zeros lie on \(|x-1|=\sqrt{2}\) or \(|x+1|=\sqrt{2}\). These block zeros can cancel in the physical partition polynomial. [Cyclic transfer and root proofs](SPECTRA.md) · [Square-torus Fourier calculation](KW_NOTES.md)

## What higher dimensions change

A satisfiable family keeps a \(K_n\) interaction graph under any positive clause reweighting on the original variables that cancels the cubic terms. Every local edge-pair skeleton contains a subdivision of the same clique. Its required orientable genus grows at least as \(\lceil(n-3)(n-4)/12\rceil\). Eliminating the private variables first makes the family exactly countable by grouping the remaining assignments by Hamming weight. The lower bound concerns the specified representations.

There is also a geometric construction for arbitrary signed graphs. Cone the graph to an apex in \(\mathbb R^4\). Face equations now suffice and the optimum is preserved. A radial edge at a high-degree vertex can touch many triangular faces, producing a parity hypergraph in the dual. The free-edge graph parity model used by planar matching cannot even copy the degree-four relation \(\{0000,1111\}\). This isolates the assumption that fails when transferring the planar argument to this complex. [Clique and four-dimensional cone proofs](GEOMETRY_LIMITS.md)

For the \(P=NP\) search, the remaining transformation needs to preserve satisfiability and control the **effective interactions after elimination**. Allowing one handle extends the exact method. Allowing arbitrarily many handles or coning in higher dimension calls for a new compression criterion.

## Reproduce

Python 3.10 or newer suffices. The Kac–Ward and spectral replays use NumPy. Matplotlib is needed only to regenerate the figure. The explorer is standalone and loads no network resources.

```sh
python3 -m pip install -r requirements.txt
python3 -B run_torus.py --verify
python3 -B run_kw.py --verify
python3 -B run_explorer.py --verify
python3 -B geometry_limits.py
python3 -B plot_modes.py
```

The three replay scripts generate their result files when `--verify` is omitted. Exact counts, winding identities, and lift checks use integer arithmetic. Floating-point computations position the spectral points and track individual eigenvalues in the explorer.
