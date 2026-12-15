"""Infer a binary repair tree from packed full and projected columns."""

from collections import deque


def rank(columns):
    """Rank of an iterable of nonnegative bit vectors over GF(2)."""
    pivots = {}
    for column in columns:
        while column:
            pivot = column.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = column
                break
            column ^= pivots[pivot]
    return len(pivots)


def projected_components(projected):
    """Return the column-index blocks of the projected binary matroid."""
    parent = list(range(len(projected)))
    sizes = [1] * len(projected)

    def find(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    pivots = {}
    for index, column in enumerate(projected):
        if type(column) is not int or column < 0:
            raise ValueError("columns must be nonnegative bit vectors")
        support = 1 << index
        while column:
            pivot = column.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = (column, support)
                break
            previous, expression = pivots[pivot]
            column ^= previous
            support ^= expression
        else:
            # The relation is the fundamental circuit of this nonbasis column.
            while support:
                bit = support & -support
                support ^= bit
                source, target = find(index), find(bit.bit_length() - 1)
                if source != target:
                    if sizes[source] > sizes[target]:
                        source, target = target, source
                    parent[source] = target
                    sizes[target] += sizes[source]

    groups = {}
    for index in range(len(projected)):
        groups.setdefault(find(index), []).append(index)
    return tuple(tuple(group) for group in groups.values())


def balanced_tree(leaves):
    """Turn ordered leaves or subtrees into a balanced rooted binary tree."""
    if not leaves:
        return None
    if len(leaves) == 1:
        return leaves[0]
    middle = len(leaves) // 2
    return balanced_tree(leaves[:middle]), balanced_tree(leaves[middle:])


def support_orders(indices, full, projected):
    """Find candidate separator orders from projected coordinate overlap."""
    key = lambda i: (projected[i], full[i], i)
    indices = sorted(indices, key=key)
    neighbors = {i: [] for i in indices}
    for position, left in enumerate(indices):
        for right in indices[position + 1:]:
            if projected[left] & projected[right]:
                neighbors[left].append(right)
                neighbors[right].append(left)

    priority = lambda i: (len(neighbors[i]), key(i))
    for i in indices:
        neighbors[i].sort(key=priority)

    def breadth_first(start):
        order = []
        visited = {start}
        queue = deque([start])
        while queue:
            vertex = queue.popleft()
            order.append(vertex)
            for other in neighbors[vertex]:
                if other not in visited:
                    visited.add(other)
                    queue.append(other)
        assert len(order) == len(indices), "a matroid component cannot split by coordinate support"
        return tuple(order)

    seed = min(indices, key=priority)
    first = breadth_first(seed)
    second = breadth_first(first[-1])
    third = breadth_first(second[-1])
    return [tuple(indices), first, second, third, tuple(reversed(second))]


def score_order(order, full, projected):
    """Score the exact dimensions of all subtree interfaces in one block."""
    total = rank(projected[i] for i in order)
    peak = total_width = 0
    pending = [(0, len(order))]
    while pending:
        start, end = pending.pop()
        body = (full[order[j]] for j in range(start, end))
        outside = (projected[order[j]] for j in range(len(order))
                   if j < start or j >= end)
        width = rank(body) - total + rank(outside)
        peak = max(width, peak)
        total_width += width
        if end - start > 1:
            middle = (start + end) // 2
            pending.extend(((start, middle), (middle, end)))
    return peak, total_width


def discover_tree(full, projected):
    """Return a rooted binary tree with zero-based original column-index leaves.

    A singleton is its original index and an empty input returns None.
    Connected projected blocks use balanced cuts of support-based orders.
    This heuristic does not optimize over all decompositions.
    """
    full, projected = tuple(full), tuple(projected)
    if len(full) != len(projected):
        raise ValueError("each full column must have a projected column")
    if any(type(column) is not int or column < 0 for column in full):
        raise ValueError("columns must be nonnegative bit vectors")

    trees = []
    for block in projected_components(projected):
        if len(block) == 1:
            trees.append(block[0])
            continue
        candidates = [block, *support_orders(block, full, projected)]
        order = min(dict.fromkeys(candidates), key=lambda order: score_order(order, full, projected))
        trees.append(balanced_tree(order))
    return balanced_tree(trees)
