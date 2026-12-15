"""Exact controls for a family with a clique in both local representations."""

from itertools import combinations, product
from math import comb
import json


def family(size):
    """Return one signed complementary-clause support per visible pair."""
    if type(size) is not int or size < 3:
        raise ValueError("expected at least three visible variables")
    return [(u, v, private) for private, (u, v)
            in enumerate(combinations(range(size), 2), size)]


def defect_counts(size):
    """Use Hamming-weight classes to aggregate the violation polynomial."""
    pairs = comb(size, 2)
    coefficients = [0] * (pairs + 1)
    for k in range(size + 1):
        crossing = k * (size - k)
        same = pairs - crossing
        multiplicity = comb(size, k) * (1 << crossing)
        for degree in range(same + 1):
            coefficients[degree] += multiplicity * comb(same, degree)
    return coefficients


def exhaustive_counts(size):
    """Evaluate each strict clause pair directly on each assignment."""
    triples = family(size)
    coefficients = [0] * (len(triples) + 1)
    for x in product((0, 1), repeat=size + len(triples)):
        violations = 0
        for a, b, c in triples:
            violations += not (x[a] or x[b] or x[c])
            violations += not ((1 ^ x[a]) or (1 ^ x[b]) or (1 ^ x[c]))
        coefficients[violations] += 1
    return coefficients


def all_local_choices(size):
    triples = family(size)
    tested = 0
    for choices in product(range(3), repeat=len(triples)):
        paths = []
        for (a, b, private), omitted in zip(triples, choices):
            available = [(a, b), (a, private), (b, private)]
            available.pop(omitted)
            if (a, b) in available:
                paths.append((a, b))
            elif (a, private) in available and (b, private) in available:
                paths.append((a, private, b))
            else:
                raise AssertionError("a visible pair has no local path")
        interiors = [p[1] for p in paths if len(p) == 3]
        assert len(interiors) == len(set(interiors))
        assert {(p[0], p[-1]) for p in paths} == set(combinations(range(size), 2))
        tested += 1
    return tested


def parity_projection():
    marked = set(range(4))
    partitions = set()
    for assignment in product(range(4), repeat=4):
        groups = {label: tuple(i for i in marked if assignment[i] == label)
                  for label in set(assignment)}
        partition = tuple(sorted(groups.values()))
        if all(len(group) % 2 == 0 for group in partition):
            partitions.add(partition)
    pattern_sets = []
    for partition in sorted(partitions):
        patterns = [bits for bits in product((0, 1), repeat=4)
                    if all(sum(bits[i] for i in group) % 2 == 0 for group in partition)]
        assert (0, 0, 0, 0) in patterns and (1, 1, 1, 1) in patterns
        pattern_sets.append(dict(marked_groups=partition, allowed_patterns=len(patterns)))
    assert sorted(row["allowed_patterns"] for row in pattern_sets) == [4, 4, 4, 8]
    return pattern_sets


def cone_control():
    """Check all face assignments and the lifted optimum on an embedded wheel."""
    edges = [(0, v) for v in range(1, 5)] + [(1, 2), (2, 3), (3, 4), (4, 1)]
    preferences = [1, 1, 0, 1, 1, 1, 1, 0]
    weights = [2, 3, 5, 7, 11, 13, 17, 19]
    vertex_states = list(product((0, 1), repeat=5))
    vertex_costs = [sum(w for (u, v), p, w in zip(edges, preferences, weights)
                        if (x[u] ^ x[v]) != p) for x in vertex_states]
    cone_costs = []
    for radial in vertex_states:
        for y in product((0, 1), repeat=len(edges)):
            if any(y_edge ^ radial[u] ^ radial[v] for y_edge, (u, v) in zip(y, edges)):
                continue
            cone_costs.append(sum(w for actual, p, w in zip(y, preferences, weights)
                                  if actual != p))
    assert sorted(cone_costs) == sorted(vertex_costs)
    assert min(cone_costs) > 0
    return dict(vertices=5, triangles=len(edges), cone_assignments_checked=1 << (5 + len(edges)),
                exact_lifts=len(cone_costs), minimum_disagreement_cost=min(cone_costs),
                radial_edge_maximum_face_degree=4)


def run():
    controls = {}
    for size in range(3, 6):
        coefficients = defect_counts(size)
        assert coefficients == exhaustive_counts(size)
        controls[size] = dict(assignments_checked=sum(coefficients), coefficients=coefficients)
    summaries = []
    for size in (3, 4, 5, 6, 7, 8, 12, 32, 64):
        pairs = comb(size, 2)
        coefficients = defect_counts(size)
        assert sum(coefficients) == 1 << (size + pairs)
        summaries.append(dict(visible_variables=size, private_variables=pairs,
                              clauses=2*pairs,
                              orientable_genus_lower_bound=((size - 3)*(size - 4) + 11)//12,
                              satisfying_assignments=coefficients[0]))
    return dict(exhaustive_polynomial_checks=controls, four_vertex_edge_choices=all_local_choices(4),
                family=summaries, cone=cone_control(), marked_face_projectors=parity_projection())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
