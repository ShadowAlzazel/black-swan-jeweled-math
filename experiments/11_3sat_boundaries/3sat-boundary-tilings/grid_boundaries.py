"""Exact live continuation types of vertex-cover CNFs on finite grids (zero-based)."""


def grid_edges(height, width):
    edges = []
    for row in range(height):
        for col in range(width):
            vertex = row * width + col
            if col + 1 < width:
                edges.append((vertex, vertex + 1))
            if row + 1 < height:
                edges.append((vertex, vertex + width))
    return edges


def adjacency(size, edges):
    neighbors = [0] * size
    for u, v in edges:
        neighbors[u] |= 1 << v
        neighbors[v] |= 1 << u
    return neighbors


def independent_neighborhoods(neighbors):
    """For each independent set, its open neighborhood. Use -1 for invalid sets."""
    table = [-1] * (1 << len(neighbors))
    table[0] = 0
    for mask in range(1, len(table)):
        bit = mask & -mask
        rest = mask ^ bit
        union = table[rest]
        if union >= 0 and not (union & bit):
            table[mask] = union | neighbors[bit.bit_length() - 1]
    return table


def submasks(mask):
    current = mask
    while current:
        yield current
        current = (current - 1) & mask
    yield 0


def live_types(past, future, neighborhoods):
    return len({neighborhoods[i] & future for i in submasks(past) if neighborhoods[i] >= 0})


def optimal_sweep(height, width):
    """Exponential-size audit of every subset, hence all variable orders, on a small grid."""
    n = height * width
    if n > 16:
        raise ValueError("the all-subsets audit is limited to 16 vertices")
    whole = (1 << n) - 1
    neighbors = adjacency(n, grid_edges(height, width))
    neighborhoods = independent_neighborhoods(neighbors)
    best = [1] * (whole + 1)
    parent_bit = [0] * (whole + 1)
    counts = [1] * (whole + 1)
    for past in range(1, whole + 1):
        counts[past] = live_types(past, whole ^ past, neighborhoods)
        choices = past
        previous = whole + 2
        while choices:
            bit = choices & -choices
            choices ^= bit
            if best[past ^ bit] < previous:
                previous = best[past ^ bit]
                parent_bit[past] = bit
        best[past] = max(previous, counts[past])
    path = []
    mask = whole
    while mask:
        bit = parent_bit[mask]
        path.append(bit.bit_length())  # one-based for readers
        mask ^= bit
    path.reverse()
    mask = 0
    trace = [counts[mask]]
    for v in path:
        mask |= 1 << (v - 1)
        trace.append(counts[mask])
    assert max(trace) == best[whole]
    return dict(height=height, width=width, cuts=1 << n, minimum_peak=best[whole],
                order_one_based=path, live_types_along_order=trace)


def binary_rank(rows):
    """Gaussian elimination of bit-packed rows over the field of two elements."""
    pivots = {}
    for row in rows:
        while row:
            col = row.bit_length() - 1
            if col not in pivots:
                pivots[col] = row
                break
            row ^= pivots[col]
    return len(pivots)


def seam_matrix(height):
    """Disjointness between the two independent zero masks facing a straight seam."""
    masks = [mask for mask in range(1 << height) if not (mask & (mask << 1))]
    rows = [sum(1 << j for j, right in enumerate(masks) if not left & right)
            for left in masks]
    return dict(height=height, masks=len(masks), distinct_rows=len(set(rows)),
                rank_mod_two=binary_rank(rows))
