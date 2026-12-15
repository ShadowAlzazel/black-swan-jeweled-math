# Discovering the repair tree from the input

The solver takes only repair supports, nonnegative integer costs, and a target parity syndrome. Each support lists the checks that a repair toggles. The solver recovers independent constraint blocks using Gaussian elimination over GF(2), proposes trees inside connected blocks, and counts the exact viable syndromes at every tree cut before allocating a table. It returns the chosen tree with zero-based original column indices at the leaves.

The automatic mode compares two representations. The full tree includes every retained repair. The deferred tree gives repairs of support at most two to an ordinary graph solver at the root. The solver chooses the smaller peak cut dimension and uses the count of join pairs and final candidates as a tie-break. That count is a proxy for work. The time for each graph completion can vary. [Proofs and examples](THEORY.md)

## Blinded experiments

Every trial permuted the repair column order and replaced the check labels with random large integers. No group identifiers, tree shape, or graph layout went into the solver.

| Input | Shuffles | Largest table in chosen tree | Minimum cost |
| --- | ---: | ---: | ---: |
| 31 groups sharing one parity bit | 5 | 2 | 63 |
| 128 groups sharing one parity bit | 5 | 2 | 256 |
| 128 independent parity bits joined by ordinary bridges | 5 | 2 | 384 |
| One connected block of 179 repairs | 8 | 8–16 | 45 |

Deferring the ordinary edges in the 128-independent-bit example leaves a root of dimension 128. This is a rank certificate for \(2^{128}\) candidate states in those tables. The experiment measures this dimension without enumerating those states. Keeping the edges in the tree exposes 128 local four-column dependencies and 127 bridges. The optimum 384 follows independently because each group has a best cost of 3 and every feasible repair leaves out the bridges.

All 570 comparisons against exhaustive repair costs agreed, covering three solver modes on 190 seeded instances. The exact width oracle found that the heuristic reached the best cut dimension on 99 of 120 small inputs. It was one bit above optimum on the other 21, and a cap set at the optimum left those trials unresolved. A strict 3SAT control lifted a satisfying assignment back to the source variables. Its paired unsatisfiable control had exactly one violated signed NAE factor at optimum. [Replay data](discovery_results.json)

## Changing the check coordinates

Duplicating each row of the incidence matrix of a complete graph makes every repair toggle four checks. Every possible tree in either current representation has a cut of dimension \(\Omega(n)\) for a graph on \(n\) vertices. This gives exponentially many states at that cut for the uncapped table method.

With the same input still scrambled, grouping check rows by identical coefficient signatures recovered the original graph without knowing which rows were duplicates. On the 6, 12, and 20 vertex controls, the raw heuristic widths were 4, 10, and 18. The raw solver returned `UNKNOWN` under a one-bit cap. The compressed version solved each target exactly using graph completion at width zero, and its selected repair verified against the original checks.

This check-row recovery runs as a separate experiment in the replay. The next test is to apply invertible XOR row operations so identical rows disappear, then recover graph incidence from the preserved column dependencies. Graphic matroid recognition gives a known starting point. Over GF(2), the fundamental circuits determine the coordinates of every column in a chosen column basis. A graph realization supplies a second set of basis columns with the same fundamental circuits, so the basis map sends every repair and the target to the graph while preserving all feasible selections and their costs. [Bixby and Cunningham, *Converting Linear Programs to Network Problems*](https://doi.org/10.1287/moor.5.3.321)

## Replay

Extract the new directory into the Fang and Fox repo root alongside the existing `results/3sat-transformation-audit/` and `results/3sat-boundary-branching/` stages.

```sh
python3 -m pip install -r results/3sat-tree-discovery/requirements.txt
python3 results/3sat-tree-discovery/run_discovery.py --verify
python3 results/3sat-tree-discovery/width_oracle.py
```

`solve_tree(columns, costs, target, mode="auto", frontier_limit=16)` exposes the witness and table statistics. `peak_live_states` counts the largest individual table. The cap bounds cut dimension, and a cap rejection returns `UNKNOWN`. The exact block decomposition holds for every binary input. Tree search within a connected block is heuristic. The method still needs a polynomial-cost way to obtain a tractable representation for every compiled 3SAT formula.
