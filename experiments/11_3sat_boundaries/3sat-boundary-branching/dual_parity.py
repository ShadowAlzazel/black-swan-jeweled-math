"""Weighted affine counting through a forest of dual parity variables.

Rows are supports of equations over zero-based input variables.
Repeated indices within a row cancel over the field with two elements.
"""

from phase_tree import forest_channel


def normalized_system(weights, rows, rhs):
    weights = [tuple(pair) for pair in weights]
    if any(len(pair) != 2 or any(type(v) is not int or v < 0 for v in pair)
           for pair in weights):
        raise ValueError("input bit weights must be pairs of nonnegative integers")
    normalized = []
    for row in rows:
        support = set()
        for variable in row:
            if type(variable) is not int or not 0 <= variable < len(weights):
                raise ValueError("row index outside the input variables")
            if variable in support:
                support.remove(variable)
            else:
                support.add(variable)
        normalized.append(support)
    rhs = list(rhs)
    if len(rhs) != len(normalized) or any(type(v) is not int or v not in (0, 1) for v in rhs):
        raise ValueError("one binary right side is required per row")
    return weights, normalized, rhs


def count_dual_forest(weights, rows, rhs):
    """Return an exact weighted count, or UNKNOWN for an unsupported dual graph."""
    weights, rows, rhs = normalized_system(weights, rows, rhs)
    columns = [[] for _ in weights]
    for r, support in enumerate(rows):
        for variable in support:
            columns[variable].append(r)
    summary = dict(status="UNKNOWN", variables=len(weights), supplied_rows=len(rows),
                   maximum_column_weight=max(map(len, columns), default=0),
                   dual_edges=0, count=None, signed_numerator=None)
    if summary["maximum_column_weight"] > 2:
        summary["reason"] = "a column touches more than two supplied parity rows"
        return summary
    vertices = [[1, (-1)**value] for value in rhs]
    factors = {}
    constant = 1
    for pair, column in zip(weights, columns):
        plus, minus = sum(pair), pair[0] - pair[1]
        if not column:
            constant *= plus
        elif len(column) == 1:
            vertices[column[0]][0] *= plus
            vertices[column[0]][1] *= minus
        else:
            key = tuple(column)
            old = factors.get(key, (1, 1, 1, 1))
            new = plus, minus, minus, plus
            factors[key] = tuple(a * b for a, b in zip(old, new))
    parent = list(range(len(rows)))

    def root(vertex):
        while parent[vertex] != vertex:
            parent[vertex] = parent[parent[vertex]]
            vertex = parent[vertex]
        return vertex

    for u, v in factors:
        a, b = root(u), root(v)
        if a == b:
            summary.update(dual_edges=len(factors), reason="the dual row graph contains a cycle")
            return summary
        parent[a] = b
    edges = [(u, v, table) for (u, v), table in sorted(factors.items())]
    numerator = constant * forest_channel(vertices, edges, [], 1, signed_inputs=True)
    denominator = 1 << len(rows)
    if numerator < 0 or numerator % denominator:
        raise AssertionError("Fourier contraction must give a nonnegative integer count")
    count = numerator // denominator
    summary.update(status="SAT" if count else "UNSAT", count=count,
                   signed_numerator=numerator, dual_edges=len(edges),
                   normalization_exponent=len(rows), reason="exact signed forest contraction")
    return summary


def witness_dual_forest(weights, rows, rhs):
    """Reconstruct a positive-weight assignment by polynomially many conditionings."""
    weights, rows, rhs = normalized_system(weights, rows, rhs)
    result = count_dual_forest(weights, rows, rhs)
    result["witness"] = None
    result["conditioning_counts"] = 0
    if result["status"] != "SAT":
        return result
    current = list(weights)
    witness = []
    for variable, (zero, one) in enumerate(weights):
        current[variable] = (zero, 0)
        trial = count_dual_forest(current, rows, rhs)
        result["conditioning_counts"] += 1
        if trial["status"] == "SAT":
            witness.append(0)
        else:
            if trial["status"] == "UNKNOWN":
                raise AssertionError("conditioning must preserve the dual forest")
            witness.append(1)
            current[variable] = (0, one)
    if any(sum(witness[v] for v in support) % 2 != b for support, b in zip(rows, rhs)):
        raise AssertionError("reconstructed witness violates a parity equation")
    if any(weights[v][value] == 0 for v, value in enumerate(witness)):
        raise AssertionError("reconstructed witness has zero weight")
    result["witness"] = witness
    return result
