"""Search for positive clause weights and check the resulting pair objective exactly."""

from fractions import Fraction
from itertools import combinations
from math import lcm, prod


def _problem(clauses, allowed_edges, anchor):
    original = [tuple(clause) for clause in clauses]
    if any(
        len(clause) != 3
        or any(type(lit) is not int or lit == 0 for lit in clause)
        or len({abs(lit) for lit in clause}) != 3
        for clause in original
    ):
        raise ValueError("expected strict clauses on three distinct nonzero integer variables")
    variables = tuple(sorted({abs(lit) for clause in original for lit in clause}))
    if anchor is None:
        anchor = max(variables, default=0) + 1
    if type(anchor) is not int or anchor <= 0 or anchor in variables:
        raise ValueError("anchor must be a fresh positive integer identifier")
    names = set(variables) | {anchor}
    allowed = set()
    for edge in allowed_edges:
        endpoints = tuple(edge)
        if (
            len(endpoints) != 2
            or any(type(v) is not int or v not in names for v in endpoints)
            or endpoints[0] == endpoints[1]
        ):
            raise ValueError("allowed edges must have distinct original or anchor endpoints")
        allowed.add(tuple(sorted(endpoints)))

    # Store the coefficients of eight times each clause's violation indicator.
    rows = {}
    for column, clause in enumerate(original):
        for size in (1, 2, 3):
            for literals in combinations(clause, size):
                monomial = tuple(sorted(abs(lit) for lit in literals))
                signs = prod(1 if lit > 0 else -1 for lit in literals)
                rows.setdefault(monomial, {})[column] = signs
    forbidden = {}
    for monomial, row in sorted(rows.items()):
        pair = tuple(sorted((*monomial, anchor))) if len(monomial) == 1 else monomial
        if len(monomial) == 3 or pair not in allowed:
            forbidden[monomial] = row
    return variables, anchor, rows, forbidden, len(original)


def _objective(problem, weights, method):
    variables, anchor, rows, _, count = problem
    denominator = lcm(*(weight.denominator for weight in weights))
    scaled = [int(denominator * weight) for weight in weights]
    constant = sum(scaled)
    pair_costs = {}
    for monomial, row in sorted(rows.items()):
        coefficient = sum(sign * scaled[i] for i, sign in row.items())
        if not coefficient:
            continue
        if len(monomial) == 3:
            raise AssertionError("a certified objective must have no cubic terms")
        pair = tuple(sorted((*monomial, anchor))) if len(monomial) == 1 else monomial
        constant -= abs(coefficient)
        pair_costs[pair] = (
            abs(coefficient) + coefficient,
            abs(coefficient) - coefficient,
        )
    return dict(
        status="CERTIFIED",
        reason=method,
        variables=variables,
        anchor=anchor,
        clause_count=count,
        weights=tuple(weights),
        penalty_scale=8 * denominator,
        constant=constant,
        pair_costs=pair_costs,
    )


def _cancels(forbidden, weights):
    return all(
        sum(sign * weights[i] for i, sign in row.items()) == 0
        for row in forbidden.values()
    )


def certify_weights(clauses, allowed_edges, weights, *, anchor=None):
    """Compile an objective only after checking positive exact rational weights."""
    problem = _problem(clauses, allowed_edges, anchor)
    weights = list(weights)
    if len(weights) != problem[-1]:
        raise ValueError("expected one weight per original clause")
    if any(type(weight) not in (int, Fraction) for weight in weights):
        raise ValueError("weights must be integers or fractions")
    weights = [Fraction(weight) for weight in weights]
    if any(weight <= 0 for weight in weights):
        raise ValueError("every clause weight must be strictly positive")
    if not _cancels(problem[3], weights):
        return dict(status="UNKNOWN", reason="the supplied weights fail an exact cancellation")
    return _objective(problem, weights, "supplied exact positive weights")


def reweight_clauses(clauses, allowed_edges, *, anchor=None):
    """Find and certify weights leaving only the graph's allowed spin interactions.

    Searches with SciPy/HiGHS. The returned objective is exact even though the
    candidate search is numerical. A wholly one-signed forbidden coefficient
    gives an exact impossibility certificate for this support, not a SAT verdict.
    """
    problem = _problem(clauses, allowed_edges, anchor)
    variables, anchor, _, forbidden, count = problem
    equal = [Fraction(1)] * count
    if _cancels(forbidden, equal):
        return _objective(problem, equal, "unit weights cancel exactly")
    for monomial, row in forbidden.items():
        if len(set(row.values())) == 1:
            return dict(
                status="IMPOSSIBLE",
                reason="a forbidden coefficient is a nonempty one-signed sum of positive weights",
                variables=variables,
                anchor=anchor,
                obstruction=dict(
                    monomial=monomial,
                    coefficient_sign=next(iter(row.values())),
                    clause_indices=tuple(row),
                ),
            )

    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix

    rid, cid, entries = [], [], []
    for i, row in enumerate(forbidden.values()):
        for j, value in row.items():
            rid.append(i)
            cid.append(j)
            entries.append(value)
    matrix = csr_matrix((entries, (rid, cid)), shape=(len(forbidden), count))
    result = linprog(
        [1] * count,
        A_eq=matrix,
        b_eq=[0] * len(forbidden),
        bounds=(1, None),
        method="highs",
    )
    if result.success:
        for bound in (10, 1_000, 1_000_000):
            weights = [Fraction(float(value)).limit_denominator(bound) for value in result.x]
            if min(weights) >= 1 and _cancels(forbidden, weights):
                return _objective(problem, weights, "rationalized LP candidate verified exactly")
    return dict(
        status="UNKNOWN",
        reason="the numerical search produced no certified positive weights",
        variables=variables,
        anchor=anchor,
        lp_status=int(result.status),
    )


def decode_witness(objective, lifted):
    """Map lifted bits to the input labels by XOR with the anchor bit."""
    anchor_value = bool(lifted[objective["anchor"]])
    return {v: bool(lifted[v]) ^ anchor_value for v in objective["variables"]}
