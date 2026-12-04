"""Recognize private petals in strict 3SAT and count through the dual forest.

Requires the preceding sibling 3sat-affine-boundary directory.
SAT witnesses use original variable identifiers and are checked against input.
"""

from pathlib import Path
import sys

AFFINE_DIR = Path(__file__).resolve().parent.parent / "3sat-affine-boundary"
if str(AFFINE_DIR) not in sys.path:
    sys.path.append(str(AFFINE_DIR))
from affine_sat import affine_solutions, extract_parity
from dual_parity import count_dual_forest


def count_petal_forest(clauses):
    original = [tuple(c) for c in clauses]
    if any(len(c) != 3 or any(type(v) is not int or v == 0 for v in c)
           or len({abs(v) for v in c}) != 3 for c in original):
        raise ValueError("expected strict clauses on three distinct nonzero integer variables")
    names = sorted({abs(v) for c in original for v in c})
    dense = {v: i + 1 for i, v in enumerate(names)}
    formula = [tuple(dense[abs(v)] if v > 0 else -dense[abs(v)] for v in c)
               for c in original]
    equations, residual = extract_parity(len(names), formula)
    core_mask = 0
    for mask, _ in equations:
        core_mask |= mask
    visible = [v for v in range(1, len(names) + 1) if core_mask >> (v - 1) & 1]
    positions = {v: i for i, v in enumerate(visible)}
    rows = [[positions[v] for v in visible if mask >> (v - 1) & 1]
            for mask, _ in equations]
    rhs = [b for _, b in equations]
    compact_equations = [(sum(1 << v for v in row), b) for row, b in zip(rows, rhs)]
    point, _, conflict = affine_solutions(len(visible), compact_equations)
    report = dict(status="UNKNOWN", count_status="UNKNOWN", decision_status="UNKNOWN",
                  recognized=False, count=None, witness=None, variables=len(names),
                  input_clauses=len(original), core_variables=len(visible),
                  core_rows=len(rows), private_petals=0)
    if point is None:
        report.update(status="UNSAT", count_status="EXACT", decision_status="UNSAT",
                      recognized=True, count=0, reason="the extracted parity core is inconsistent",
                      xor_refutation=[
                          dict(variables=[names[visible[v] - 1] for v in rows[i]], rhs=rhs[i])
                          for i in conflict])
        return report
    occurrences = {}
    for clause in residual:
        for literal in clause:
            variable = abs(literal)
            occurrences[variable] = occurrences.get(variable, 0) + 1
    petals = []
    weights = [[1, 1] for _ in visible]
    for clause in residual:
        central = [v for v in clause if abs(v) in positions]
        leaves = [v for v in clause if abs(v) not in positions]
        if len(central) != 1 or len(leaves) != 2 or any(occurrences[abs(v)] != 1 for v in leaves):
            report["reason"] = "the residual contains a clause outside the private-petal pattern"
            return report
        central = central[0]
        zero, one = (3, 4) if central > 0 else (4, 3)
        weights[positions[abs(central)]][0] *= zero
        weights[positions[abs(central)]][1] *= one
        petals.append((central, leaves))
    result = count_dual_forest(weights, rows, rhs)
    witness = dict.fromkeys(names, False)
    for v, i in positions.items():
        witness[names[v - 1]] = bool(point >> i & 1)
    for central, leaves in petals:
        central_value = witness[names[abs(central) - 1]]
        if central_value != (central > 0):
            leaf = leaves[0]
            witness[names[abs(leaf) - 1]] = leaf > 0
    if not all(any(witness[abs(v)] == (v > 0) for v in c) for c in original):
        raise AssertionError("private-petal witness fails the original strict formula")
    report.update(status=result["status"], count=result["count"], recognized=True,
                  decision_status="SAT", count_status="EXACT" if result["count"] is not None else "UNKNOWN",
                  private_petals=len(petals), dual_edges=result["dual_edges"],
                  maximum_column_weight=result["maximum_column_weight"],
                  witness=witness, reason=result["reason"])
    if result["status"] == "UNSAT":
        raise AssertionError("positive petal weights and a consistent core have a model")
    return report
