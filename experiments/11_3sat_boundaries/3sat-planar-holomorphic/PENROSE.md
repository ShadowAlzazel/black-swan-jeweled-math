# Robinson triangles as planar SAT controls

The generator builds two finite patches with identical geometry and exactly one changed literal occurrence. At depth four the patch has 232 Boolean vertices and 421 signed not-all-equal factors. The planted coloring satisfies all 421 factors. In the twisted version, the exact maximum is 420.

## Golden subdivision with exact vertex identities

Begin with ten acute Robinson triangles around a regular decagon, alternating the orientation of their ordered endpoints. Each step subdivides both acute and obtuse triangles using the same golden fraction \(\varphi^{-1}\). The acute triangle produces one triangle of each type, and the obtuse triangle produces one acute and two obtuse triangles. This is the Robinson-triangle subdivision used to draw Penrose tilings. [Subdivision rules and wheel seed](https://preshing.com/20110831/penrose-tiling-explained/)

Write \(\zeta=e^{\pi i/5}\). Decagon vertices are powers of \(\zeta\), and

\[
\Phi_{10}(\zeta)=\zeta^4-\zeta^3+\zeta^2-\zeta+1=0,\qquad
\varphi^{-1}=\zeta^2-\zeta^3 .
\]

Every subdivision point can be stored as four integer coefficients in the basis \(1,\zeta,\zeta^2,\zeta^3\). Equality of those four coefficients gives exact vertex identification. The generator checks edge multiplicities, connectedness, the disk Euler characteristic and a single simple perimeter. Floating coordinates are used for drawing and orienting the perimeter. An exterior triangle attached to a perimeter edge lies in its outward normal strip. Distinct strips of the convex decagon have disjoint interiors.

## One sign creates a global contradiction

The generator picks reproducible Boolean values at the mesh vertices. If a triangle is monochromatic in this coloring, negating its third literal makes its NAE factor true. Every triangle therefore gets a signed factor satisfied by the reference coloring.

For each perimeter edge \((u,v)\), require \(x_u\oplus x_v=d_{uv}\), where \(d_{uv}\) is the reference coloring's edge difference. Write \(\ell_v=x_v\) if \(d_{uv}=1\) and \(\ell_v=\neg x_v\) if \(d_{uv}=0\). Two factors \(\operatorname{NAE}(x_u,\ell_v,z)\) and \(\operatorname{NAE}(x_u,\ell_v,\neg z)\) for a private exterior bit \(z\) together enforce \(x_u\ne \ell_v\).

At the designated edge, a second exterior triangle makes it possible to flip exactly one literal occurrence. Two factors \(\operatorname{NAE}(x_u,\neg z,q)\) and \(\operatorname{NAE}(x_u,\neg z,\neg q)\) force \(z=x_u\). One more factor \(\operatorname{NAE}(x_u,\ell_v,z)\) imposes \(x_u\ne\ell_v\). Negating \(\ell_v\) in this final factor changes the required edge difference. The XOR of the required differences around the perimeter changes from zero to one, and every actual vertex coloring has XOR zero around a closed cycle. Hence at least one factor must fail. The same planted coloring fails exactly the changed factor, which proves the exact optimum.

| Subdivision depth | Mesh triangles | All vertices | Perimeter edges | Cycle rank | Optimal NAE factors, base | Optimal NAE factors, twist |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 50 | 42 | 10 | 61 | 71 | 70 |
| 3 | 130 | 97 | 20 | 151 | 171 | 170 |
| 4 | 340 | 232 | 40 | 381 | 421 | 420 |
| 5 | 890 | 537 | 60 | 951 | 1,011 | 1,010 |

Cycle rank here is for the full graph containing all three edge pairs of each factor. Pair aggregation can lower the cycle rank of the effective weighted graph.

The `make_patch` entry point in [penrose_patch.py](penrose_patch.py) returns the signed factors, subdivided mesh triangles, exterior triangles, drawing coordinates and known optimum. The reference coloring returned for the twisted case exhibits the one-factor deficit. All satisfiability and optimum claims follow from integer literals and the perimeter parity proof.
