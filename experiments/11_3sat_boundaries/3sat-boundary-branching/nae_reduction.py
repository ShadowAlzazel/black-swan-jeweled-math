"""Exact decision reduction from strict 3SAT to complementary clause pairs.

The output has one shared anchor and one private selector per distinct clause.
Only occurring variable identifiers are compacted. All witnesses use sparse maps.
"""

from itertools import product


def encode(clauses):
    original = set()
    for raw in clauses:
        clause = tuple(raw)
        if (len(clause) != 3 or any(type(v) is not int or v == 0 for v in clause)
                or len({abs(v) for v in clause}) != 3):
            raise ValueError("expected three nonzero integer literals on distinct variables")
        original.add(tuple(sorted(clause, key=abs)))
    original = sorted(original)
    used = sorted({abs(v) for clause in original for v in clause})
    indices = {v: i + 1 for i, v in enumerate(used)}
    anchor = len(used) + 1
    factors, output, selectors = [], [], []
    for offset, clause in enumerate(original, 1):
        a, b, c = (indices[abs(v)] if v > 0 else -indices[abs(v)] for v in clause)
        selector = anchor + offset
        selectors.append(selector)
        factors.extend(((a, b, selector), (-selector, c, anchor)))
    for factor in factors:
        output.extend((factor, tuple(-lit for lit in factor)))
    return dict(source_clauses=original, original_variables=used, anchor=anchor,
                selectors=selectors, nae_factors=factors, clauses=output,
                variables=anchor + len(original),
                cycle_rank_lower_bound=max(0, len(original) - len(used)))


def holds(clauses, values):
    return all(any(values[abs(v)] == (v > 0) for v in clause) for clause in clauses)


def lift_source(encoded, encoded_values):
    """A global complement makes the anchor zero and recovers a source witness."""
    anchor = bool(encoded_values[encoded["anchor"]])
    values = {v: bool(encoded_values[i]) ^ anchor
              for i, v in enumerate(encoded["original_variables"], 1)}
    if not holds(encoded["clauses"], encoded_values) or not holds(encoded["source_clauses"], values):
        raise ValueError("the encoded assignment does not lift to a source witness")
    return values


def extend_source(encoded, values, anchor=False):
    if type(anchor) is not bool:
        raise ValueError("anchor must be a Boolean")
    if not holds(encoded["source_clauses"], values):
        raise ValueError("source assignment must satisfy all clauses")
    extension = {i: bool(values[v]) ^ anchor
                 for i, v in enumerate(encoded["original_variables"], 1)}
    extension[encoded["anchor"]] = anchor
    for clause, selector in zip(encoded["source_clauses"], encoded["selectors"]):
        a, b, _ = [bool(values[abs(v)]) == (v > 0) for v in clause]
        selected = not a if a == b else False
        extension[selector] = selected ^ anchor
    if not holds(encoded["clauses"], extension):
        raise AssertionError("source extension failed")
    return extension


def edge_choices(factor):
    a, b, c = sorted(abs(v) for v in factor)
    triangle = ((a, b), (a, c), (b, c))
    return tuple(frozenset(triangle[j] for j in range(3) if j != omitted)
                 for omitted in range(3))


def skeleton_rank(encoded, choices):
    if len(choices) != len(encoded["nae_factors"]):
        raise ValueError("choose one local spanning pair for each factor")
    edges = set()
    for factor, choice in zip(encoded["nae_factors"], choices):
        if type(choice) is not int or choice not in (0, 1, 2):
            raise ValueError("pair choice must be zero, one or two")
        edges.update(edge_choices(factor)[choice])
    if not encoded["source_clauses"]:
        return 0
    # Every gadget connects its three original variables to the shared anchor.
    rank = len(edges) - encoded["variables"] + 1
    if rank < encoded["cycle_rank_lower_bound"]:
        raise AssertionError("local skeleton violates the selector degree lower bound")
    return rank


def all_small_skeleton_ranks(encoded):
    return [skeleton_rank(encoded, list(choices))
            for choices in product(range(3), repeat=len(encoded["nae_factors"]))]
