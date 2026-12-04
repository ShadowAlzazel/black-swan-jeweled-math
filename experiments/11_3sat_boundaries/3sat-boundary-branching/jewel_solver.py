"""Try exact difference transport, affine charts, then adaptive decomposition.

All resource limits belong to the supplied methods. UNKNOWN is a possible answer.
The command line accepts strict 3-CNF DIMACS and returns a sparse checked witness.
"""

import argparse
import json
from pathlib import Path
import sys

from adaptive_boundary import decide as adaptive_decide
from difference_transport import decide_difference

PREVIOUS = Path(__file__).resolve().parent.parent / "3sat-boundary-tilings"
if str(PREVIOUS) not in sys.path:
    sys.path.append(str(PREVIOUS))
from affine_chart import decide_affine
from affine_sat import read_dimacs
from symbolic_boundary import normalize, satisfied


def decide(clauses, depth_limit=4, chart_budget=1):
    if any(type(v) is not int or v < 0 for v in (depth_limit, chart_budget)):
        raise ValueError("depth_limit and chart_budget must be nonnegative integers")
    original = [tuple(c) for c in clauses]
    formula = normalize(original)
    if any(len(c) > 3 for c in formula):
        raise ValueError("expected normalized clauses of width at most three")
    strict = all(len(c) == 3 and len({abs(v) for v in c}) == 3 for c in original)
    attempts = []

    def finish(name, result):
        result = dict(result)
        witness = result.pop("witness")
        attempts.append(dict(method=name, **result))
        if result["status"] == "SAT" and not satisfied(original, witness):
            raise AssertionError("combined solver witness fails an original clause")
        return dict(status=result["status"], witness=witness, method=name, attempts=list(attempts),
                    depth_limit=depth_limit, chart_budget=chart_budget)

    if strict:
        n = max((abs(v) for c in original for v in c), default=0)
        result = decide_difference(n, original)
        finished = finish("difference_transport", result)
        if result["status"] != "UNKNOWN":
            return finished
        result = decide_affine(n, original, budget=chart_budget)
        finished = finish("affine_chart", result)
        if result["status"] != "UNKNOWN":
            return finished
    return finish("adaptive_components", adaptive_decide(original, depth_limit))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cnf", type=Path)
    parser.add_argument("--depth", type=int, default=4)
    parser.add_argument("--chart-budget", type=int, default=1)
    args = parser.parse_args()
    try:
        _, clauses = read_dimacs(args.cnf)
        print(json.dumps(decide(clauses, args.depth, args.chart_budget), indent=2))
    except (ValueError, OSError) as error:
        parser.exit(2, str(error) + "\n")
