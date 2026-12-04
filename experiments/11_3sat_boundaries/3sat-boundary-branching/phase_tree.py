"""Exact two-channel parity counts on forests and simple cycles.

An edge is (u, v, (B00, B01, B10, B11)) with zero-based endpoints.
Counting inputs are nonnegative integers. The forest channel has an explicit
signed-input option for exact Fourier contractions in dual_parity.py.
"""


def validate(weights, edges, support, signed=False):
    size = len(weights)
    if any(len(w) != 2 or any(type(a) is not int or (a < 0 and not signed) for a in w) for w in weights):
        raise ValueError("each vertex needs two integer weights with the permitted signs")
    selected = set()
    for v in support:
        if type(v) is not int or not 0 <= v < size:
            raise ValueError("parity support outside the vertex range")
        if v in selected:
            selected.remove(v)
        else:
            selected.add(v)
    seen = set()
    for u, v, table in edges:
        if type(u) is not int or type(v) is not int or not 0 <= u < size or not 0 <= v < size or u == v:
            raise ValueError("edge endpoints must be distinct vertices in range")
        if len(table) != 4 or any(type(a) is not int or (a < 0 and not signed) for a in table):
            raise ValueError("an edge table needs four integer entries with the permitted signs")
        key = min(u, v), max(u, v)
        if key in seen:
            raise ValueError("combine parallel edge relations before calling")
        seen.add(key)
    return selected


def forest_channel(weights, edges, support, sign, *, signed_inputs=False):
    """Sum weights times sign**support_parity, validating that the graph is a forest."""
    if sign not in (1, -1):
        raise ValueError("the parity character must be +1 or -1")
    edges = list(edges)
    selected = validate(weights, edges, support, signed=signed_inputs)
    neighbors = [[] for _ in weights]
    for u, v, table in edges:
        a, b, c, d = table
        neighbors[u].append((v, (a, b, c, d)))
        neighbors[v].append((u, (a, c, b, d)))
    parent = [-1] * len(weights)
    order, roots = [], []
    for root in range(len(weights)):
        if parent[root] != -1:
            continue
        parent[root] = root
        roots.append(root)
        stack = [root]
        while stack:
            v = stack.pop()
            order.append(v)
            for u, _ in neighbors[v]:
                if u == parent[v]:
                    continue
                if parent[u] != -1:
                    raise ValueError("the edge graph contains a cycle")
                parent[u] = v
                stack.append(u)
    messages = [None] * len(weights)
    for v in reversed(order):
        zero, one = weights[v]
        if v in selected:
            one *= sign
        for u, (a, b, c, d) in neighbors[v]:
            if parent[u] == v and u != v:
                child_zero, child_one = messages[u]
                zero *= a * child_zero + b * child_one
                one *= c * child_zero + d * child_one
        messages[v] = zero, one
    total = 1
    for root in roots:
        total *= sum(messages[root])
    return total


def matrix_product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h


def cycle_channel(weights, tables, support, sign):
    """Trace of ordered transfer matrices around a simple cycle."""
    size = len(weights)
    if size < 3 or len(tables) != size:
        raise ValueError("a simple cycle needs at least three matching vertices and edges")
    if sign not in (1, -1):
        raise ValueError("the parity character must be +1 or -1")
    edges = [(v, (v + 1) % size, table) for v, table in enumerate(tables)]
    selected = validate(weights, edges, support)
    transfer = 1, 0, 0, 1
    for v, ((zero, one), (a, b, c, d)) in enumerate(zip(weights, tables)):
        if v in selected:
            one *= sign
        transfer = matrix_product(transfer, (zero * a, zero * b, one * c, one * d))
    return transfer[0] + transfer[3]


def counts_from_channels(plus, minus):
    numerators = plus + minus, plus - minus
    if any(v < 0 or v % 2 for v in numerators):
        raise AssertionError("nonnegative integer factors must give integral parity counts")
    return dict(even=numerators[0] // 2, odd=numerators[1] // 2,
                ordinary_channel=plus, phase_channel=minus)


def forest_counts(weights, edges, support):
    edges, support = list(edges), list(support)
    return counts_from_channels(forest_channel(weights, edges, support, 1),
                                forest_channel(weights, edges, support, -1))


def cycle_counts(weights, tables, support):
    support = list(support)
    return counts_from_channels(cycle_channel(weights, tables, support, 1),
                                cycle_channel(weights, tables, support, -1))
