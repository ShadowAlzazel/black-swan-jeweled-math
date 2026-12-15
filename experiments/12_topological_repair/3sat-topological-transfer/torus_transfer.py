"""Exact min-plus transfer for square and triangular grid tori."""

from itertools import combinations


def grid_edges(length, width, diagonal=False):
    if any(type(value) is not int or value < 3 for value in (length, width)):
        raise ValueError("both torus dimensions must be integers of at least three")
    directions = ("x", "y", "d") if diagonal else ("x", "y")
    return [(column, row, direction) for column in range(length)
            for row in range(width) for direction in directions]


def edge_ends(length, width, edge):
    column, row, direction = edge
    if direction == "x":
        return ((column, row), ((column + 1) % length, row))
    if direction == "y":
        return ((column, row), (column, (row + 1) % width))
    if direction == "d":
        return ((column, row), ((column + 1) % length, (row + 1) % width))
    raise ValueError("unknown edge direction")


def edge_label(length, width, edge, spins, twist):
    column, row, direction = edge
    left, right = edge_ends(length, width, edge)
    flip_x = twist[0] if column == length - 1 and direction in ("x", "d") else 0
    flip_y = twist[1] if row == width - 1 and direction in ("y", "d") else 0
    return spins[left[0]][left[1]] ^ spins[right[0]][right[1]] ^ flip_x ^ flip_y


def inspect_labels(length, width, labels, *, diagonal=False):
    """Check the local face conditions and the two winding parities independently."""
    edges = grid_edges(length, width, diagonal)
    if set(labels) != set(edges) or any(type(bit) is not int or bit not in (0, 1)
                                      for bit in labels.values()):
        raise ValueError("supply one integer bit for each grid edge")
    odd = []
    for column in range(length):
        for row in range(width):
            bottom = labels[column, row, "x"]
            right = labels[(column + 1) % length, row, "y"]
            top = labels[column, (row + 1) % width, "x"]
            left = labels[column, row, "y"]
            if diagonal:
                diag = labels[column, row, "d"]
                if bottom ^ right ^ diag:
                    odd.append([column, row, 0])
                if left ^ top ^ diag:
                    odd.append([column, row, 1])
            elif bottom ^ right ^ top ^ left:
                odd.append([column, row, 0])
    holonomy = [sum(labels[column, 0, "x"] for column in range(length)) % 2,
                sum(labels[0, row, "y"] for row in range(width)) % 2]
    return dict(face_count=length * width * (2 if diagonal else 1), odd_faces=odd,
                holonomy=holonomy, lifts=not odd and holonomy == [0, 0])


def _matrices(length, width, costs, diagonal, y_twist):
    states = [[(index >> row) & 1 for row in range(width)] for index in range(1 << width)]
    vertical, crossing = [], []
    for column in range(length):
        vertical.append([
            sum(costs[column, row, "y"][bits[row] ^ bits[(row + 1) % width]
                                        ^ (y_twist if row == width - 1 else 0)]
                for row in range(width))
            for bits in states
        ])
        horizontal = [costs[column, row, "x"] for row in range(width)]
        diagonals = [costs[column, row, "d"] for row in range(width)] if diagonal else []
        matrix = []
        for left in states:
            entries = []
            for right in states:
                val = sum(pair[left[row] ^ right[row]] for row, pair in enumerate(horizontal))
                val += sum(pair[left[row] ^ right[(row + 1) % width]
                                ^ (y_twist if row == width - 1 else 0)]
                           for row, pair in enumerate(diagonals))
                entries.append(val)
            matrix.append(entries)
        crossing.append(matrix)
    return states, vertical, crossing


def solve_torus(length, width, costs, *, diagonal=False):
    """Minimize integer pair costs in all four winding sectors.

    Edge keys are (column,row,direction). A missing pair costs (0,0).
    Sector keys are '00','01','10','11', in horizontal/vertical order.
    Only '00' is the original periodic spin problem.
    """
    edges = grid_edges(length, width, diagonal)
    edge_set = set(edges)
    if costs.keys() - edge_set:
        raise ValueError("a pair is outside the selected torus grid")
    compiled = {}
    for edge in edges:
        pair = costs.get(edge, (0, 0))
        if len(pair) != 2 or any(type(value) is not int for value in pair):
            raise ValueError("pair costs must be two integers")
        compiled[edge] = tuple(pair)
    preferred = {edge: int(different < equal) for edge, (equal, different) in compiled.items()}
    preference_checks = inspect_labels(length, width, preferred, diagonal=diagonal)
    base_cost = sum(min(pair) for pair in compiled.values())

    best = {}
    for y_twist in (0, 1):
        states, vertical, crossing = _matrices(length, width, compiled, diagonal, y_twist)
        size = len(states)
        all_bits = size - 1
        # Flipping all spins leaves all costs unchanged, so pin the first bit to zero.
        for first in range(0, size, 2):
            scores = [vertical[0][first] + crossing[0][first][state] + vertical[1][state]
                      for state in range(size)]
            history = [[first] * size]
            for column in range(1, length - 1):
                transfer = crossing[column]
                parents, updated = [], []
                for right in range(size):
                    left = min(range(size), key=lambda index: scores[index] + transfer[index][right])
                    parents.append(left)
                    updated.append(scores[left] + transfer[left][right] + vertical[column + 1][right])
                scores = updated
                history.append(parents)
            for x_twist in (0, 1):
                target = first ^ (all_bits if x_twist else 0)
                closing = crossing[-1]
                last = min(range(size), key=lambda index: scores[index] + closing[index][target])
                score = scores[last] + closing[last][target]
                key = f"{x_twist}{y_twist}"
                if key in best and score >= best[key]["minimum_cost"]:
                    continue
                columns = [last]
                for parents in reversed(history):
                    columns.append(parents[columns[-1]])
                spins = [states[index] for index in reversed(columns)]
                assert spins[0] == states[first]
                best[key] = dict(minimum_cost=score, spins=spins, twist=[x_twist, y_twist])

    for item in best.values():
        labels = {edge: edge_label(length, width, edge, item["spins"], item["twist"])
                  for edge in edges}
        checks = inspect_labels(length, width, labels, diagonal=diagonal)
        if checks["odd_faces"] or checks["holonomy"] != item["twist"]:
            raise AssertionError("a transferred boundary violates its topological conditions")
        actual_cost = sum(compiled[edge][value] for edge, value in labels.items())
        if actual_cost != item["minimum_cost"]:
            raise AssertionError("the transferred witness has incorrect cost")
        item.update(
            repair_edges=[list(edge) for edge in edges if labels[edge] != preferred[edge]],
            repair_cost=actual_cost - base_cost,
            face_checks=checks,
        )
    return dict(length=length, width=width, diagonal=diagonal, boundary_states=1 << width,
                edge_count=len(edges), base_cost=base_cost, preferred_checks=preference_checks,
                sectors=best)


def solve_nae(length, width, factors, *, diagonal=True):
    """Optimize signed NAE on triangular faces, using one-based column-major IDs."""
    edges = grid_edges(length, width, diagonal)
    pair_edges = {tuple(sorted(1 + x*width + y for x, y in edge_ends(length, width, edge))): edge
                  for edge in edges}
    face_triples = set()
    if diagonal:
        for x in range(length):
            for y in range(width):
                a = 1 + x*width + y
                b = 1 + ((x + 1) % length)*width + y
                c = 1 + x*width + (y + 1) % width
                d = 1 + ((x + 1) % length)*width + (y + 1) % width
                face_triples.update((frozenset((a, b, d)), frozenset((a, c, d))))
    costs = {}
    factors = [tuple(factor) for factor in factors]
    for factor in factors:
        if (len(factor) != 3 or any(type(v) is not int or not 1 <= abs(v) <= length*width
                                   for v in factor)
                or len({abs(v) for v in factor}) != 3):
            raise ValueError("expected three distinct signed grid variables per factor")
        if frozenset(map(abs, factor)) not in face_triples:
            raise ValueError("an NAE factor must lie on a triangular face")
        for a, b in combinations(factor, 2):
            pair = tuple(sorted((abs(a), abs(b))))
            entries = costs.setdefault(pair_edges[pair], [0, 0])
            entries[int((a < 0) != (b < 0))] += 1
    result = solve_torus(length, width, costs, diagonal=diagonal)
    for sector in result["sectors"].values():
        excess = sector["minimum_cost"] - len(factors)
        if excess < 0 or excess % 2:
            raise AssertionError("the NAE cost must equal factors plus twice the violations")
        sector["minimum_violations"] = excess // 2
        sector["maximum_satisfied"] = len(factors) - excess // 2
    periodic = result["sectors"]["00"]
    spins = periodic["spins"]
    witness = {x*width + y + 1: spins[x][y] for x in range(length) for y in range(width)}
    actual = sum(len({witness[abs(v)] ^ (v < 0) for v in factor}) == 1 for factor in factors)
    assert actual == periodic["minimum_violations"]
    result.update(status="UNSAT" if actual else "SAT", witness=witness, factors=len(factors),
                  minimum_violations=actual, maximum_satisfied=len(factors) - actual)
    return result
