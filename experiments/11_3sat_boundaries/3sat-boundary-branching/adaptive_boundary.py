"""Adaptive exact CNF decision with a depth cap and independent components.

Only occurring variable identifiers are allocated. The sibling tilings
experiment supplies the existing normalization and binary resolution sweep.
"""

from itertools import combinations
from pathlib import Path
import sys

TILINGS = Path(__file__).resolve().parent.parent / "3sat-boundary-tilings"
if str(TILINGS) not in sys.path:
    sys.path.append(str(TILINGS))
from symbolic_boundary import binary_sweep, fold_pairs, normalize, restrict, satisfied


def unit_reduce(formula):
    """Return simplified clauses, implied values, and whether a conflict occurred."""
    values = {}
    while True:
        if frozenset() in formula:
            return formula, values, True
        units = {}
        for clause in formula:
            if len(clause) == 1:
                literal = next(iter(clause))
                variable, value = abs(literal), literal > 0
                if variable in units and units[variable] != value:
                    return {frozenset()}, values, True
                units[variable] = value
        if not units:
            return formula, values, False
        values.update(units)
        formula = restrict(formula, units)


def graph_of(formula):
    graph = {abs(literal): set() for clause in formula for literal in clause}
    for clause in formula:
        for left, right in combinations(sorted(abs(literal) for literal in clause), 2):
            graph[left].add(right)
            graph[right].add(left)
    return graph


def graph_components(graph, omitted=None):
    unseen = set(graph)
    unseen.discard(omitted)
    groups = []
    while unseen:
        first = min(unseen)
        unseen.remove(first)
        group, stack = {first}, [first]
        while stack:
            for neighbor in graph[stack.pop()]:
                if neighbor in unseen:
                    unseen.remove(neighbor)
                    group.add(neighbor)
                    stack.append(neighbor)
        groups.append(group)
    return groups


def split_formula(formula, graph):
    groups = graph_components(graph)
    location = {v: i for i, group in enumerate(groups) for v in group}
    parts = [set() for _ in groups]
    for clause in formula:
        parts[location[abs(next(iter(clause)))]].add(clause)
    return parts


def choose_separator(formula, graph):
    """Find a balanced single-vertex deletion using a polynomial exhaustive scan."""
    frequency = dict.fromkeys(graph, 0)
    for clause in formula:
        for literal in clause:
            frequency[abs(literal)] += 1
    return min(graph, key=lambda v: (
        max(map(len, graph_components(graph, v)), default=0), -frequency[v], v))


def decide(clauses, depth_limit):
    """Return SAT, UNSAT, or UNKNOWN after at most depth_limit branchings per path."""
    if type(depth_limit) is not int or depth_limit < 0:
        raise ValueError("depth_limit must be a nonnegative integer")
    original = [tuple(clause) for clause in clauses]
    formula = normalize(original)
    if any(len(clause) > 3 for clause in formula):
        raise ValueError("expected normalized clauses of width at most three")
    names = sorted({abs(literal) for clause in original for literal in clause})
    statistics = dict(calls=0, branch_nodes=0, component_splits=0, binary_calls=0,
                      unit_assignments=0, maximum_branch_depth=0, unknown_leaves=0,
                      peak_binary_clauses=0, candidate_resolvents=0)

    def solve(current, remaining, depth):
        statistics["calls"] += 1
        statistics["maximum_branch_depth"] = max(statistics["maximum_branch_depth"], depth)
        current, implied, conflict = unit_reduce(fold_pairs(current))
        statistics["unit_assignments"] += len(implied)
        if conflict:
            return "UNSAT", None
        if not current:
            return "SAT", implied
        graph = graph_of(current)
        if all(len(clause) <= 2 for clause in current):
            witness, peak, pairs = binary_sweep(current, sorted(graph))
            statistics["binary_calls"] += 1
            statistics["peak_binary_clauses"] = max(statistics["peak_binary_clauses"], peak)
            statistics["candidate_resolvents"] += pairs
            if witness is None:
                return "UNSAT", None
            return "SAT", implied | witness
        parts = split_formula(current, graph)
        if len(parts) > 1:
            statistics["component_splits"] += 1
            combined, unknown = dict(implied), False
            for part in parts:
                status, witness = solve(part, remaining, depth)
                if status == "UNSAT":
                    return "UNSAT", None
                if status == "UNKNOWN":
                    unknown = True
                else:
                    combined.update(witness)
            return ("UNKNOWN", None) if unknown else ("SAT", combined)
        if remaining == 0:
            statistics["unknown_leaves"] += 1
            return "UNKNOWN", None
        variable = choose_separator(current, graph)
        statistics["branch_nodes"] += 1
        unknown = False
        for value in (False, True):
            status, witness = solve(restrict(current, {variable: value}), remaining - 1, depth + 1)
            if status == "SAT":
                return "SAT", implied | {variable: value} | witness
            unknown |= status == "UNKNOWN"
        return ("UNKNOWN", None) if unknown else ("UNSAT", None)

    status, witness = solve(formula, depth_limit, 0)
    if status == "SAT":
        complete = dict.fromkeys(names, False)
        complete.update(witness)
        if not satisfied(original, complete):
            raise AssertionError("adaptive witness fails an original clause")
        witness = complete
    return dict(status=status, witness=witness, depth_limit=depth_limit,
                occurring_variables=len(names), **statistics)
