"""Finite Robinson triangle patches with an exact one-literal SAT/UNSAT pair."""

from collections import Counter
from itertools import pairwise
import math
import random


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def rotate(point):
    """Multiply by zeta = exp(pi i / 5) in Z[zeta]."""
    a, b, c, d = point
    return -d, a + d, b - d, c + d


def golden_split(a, b):
    """Return a + (b - a)/phi, exactly in the cyclotomic basis."""
    delta = subtract(b, a)
    squared = rotate(rotate(delta))
    return add(a, subtract(squared, rotate(squared)))


def robinson_triangles(depth):
    """Subdivide a wheel of ten acute triangles."""
    if type(depth) is not int or depth < 0:
        raise ValueError("depth must be a nonnegative integer")
    center = (0, 0, 0, 0)
    ring = [(1, 0, 0, 0)]
    for _ in range(9):
        ring.append(rotate(ring[-1]))
    triangles = []
    for i, (b, c) in enumerate(pairwise(ring + ring[:1])):
        if i % 2 == 0:
            b, c = c, b
        triangles.append((0, center, b, c))

    for _ in range(depth):
        refined = []
        for kind, a, b, c in triangles:
            if kind == 0:
                split = golden_split(a, b)
                refined.extend(((0, c, split, b), (1, split, c, a)))
            else:
                left = golden_split(b, a)
                right = golden_split(b, c)
                refined.extend(((1, right, c, a), (1, left, right, b), (0, right, left, a)))
        triangles = refined
    return triangles


def triangle_edges(triangle):
    a, b, c = triangle
    return tuple(tuple(sorted(edge)) for edge in ((a, b), (b, c), (c, a)))


def outer_cycle(vertices, triangles, points):
    incidences = Counter(edge for triangle in triangles for edge in triangle_edges(triangle))
    if set(incidences.values()) - {1, 2}:
        raise AssertionError("the substitution has a nonmanifold edge")
    if len(vertices) - len(incidences) + len(triangles) != 1:
        raise AssertionError("the patch does not have disk Euler characteristic")
    boundary = {}
    complete_graph = {v: [] for v in vertices}
    for (a, b), count in incidences.items():
        complete_graph[a].append(b)
        complete_graph[b].append(a)
        if count == 1:
            boundary.setdefault(a, []).append(b)
            boundary.setdefault(b, []).append(a)
    if not boundary or any(len(neighbors) != 2 for neighbors in boundary.values()):
        raise AssertionError("the patch perimeter is not a union of cycles")

    pending = [min(vertices)]
    visited = set(pending)
    while pending:
        for neighbor in complete_graph[pending.pop()]:
            if neighbor not in visited:
                visited.add(neighbor)
                pending.append(neighbor)
    if len(visited) != len(vertices):
        raise AssertionError("the patch graph is disconnected")

    start = min(boundary)
    cycle = [start]
    previous, current = start, min(boundary[start])
    seen = {start}
    while current != start:
        if current in seen:
            raise AssertionError("the patch perimeter revisits a vertex")
        cycle.append(current)
        seen.add(current)
        following = next(v for v in boundary[current] if v != previous)
        previous, current = current, following
    if len(seen) != len(boundary):
        raise AssertionError("the patch perimeter contains several cycles")
    area_twice = sum((points[u].conjugate() * points[v]).imag
                     for u, v in pairwise(cycle + cycle[:1]))
    if area_twice < 0:
        cycle = cycle[:1] + list(reversed(cycle[1:]))
    return list(pairwise(cycle + cycle[:1])), len(incidences)


def satisfies_nae(factor, values):
    return len({values[abs(lit)] ^ (lit < 0) for lit in factor}) == 2


def make_patch(depth=4, *, twisted=False, seed=371):
    """Return one-based vertex maps, signed NAE factors and exact reference scores.

    The coordinates are for drawing. All vertex identifications are exact before
    conversion. The reference witness fails exactly one factor in a twisted patch.
    """
    if type(twisted) is not bool:
        raise ValueError("twisted must be Boolean")
    exact = robinson_triangles(depth)
    vertex_ids = {}
    triangles, tile_types = [], []
    for kind, *points in exact:
        triangle = tuple(vertex_ids.setdefault(point, len(vertex_ids) + 1) for point in points)
        if len(set(triangle)) != 3:
            raise AssertionError("the substitution contains a degenerate triangle")
        triangles.append(triangle)
        tile_types.append("acute" if kind == 0 else "obtuse")

    zeta = complex(math.cos(math.pi / 5), math.sin(math.pi / 5))
    powers = tuple(zeta ** j for j in range(4))
    coordinates = {i: sum(coefficient * power for coefficient, power in zip(p, powers))
                   for p, i in vertex_ids.items()}
    boundary, mesh_edges = outer_cycle(coordinates, triangles, coordinates)
    rng = random.Random(seed)
    witness = {i: bool(rng.getrandbits(1)) for i in coordinates}
    factors = []
    for a, b, c in triangles:
        factor = (a, b, c)
        if witness[a] == witness[b] == witness[c]:
            factor = (a, b, -c)
        factors.append(factor)

    petals = []
    boundary_requirements = []
    perturbed_factor = None
    for i, (u, v) in enumerate(boundary):
        start, end = coordinates[u], coordinates[v]
        along = end - start
        outward = -1j * along
        z = len(coordinates) + 1
        coordinates[z] = start + 0.5 * along + 0.22 * outward
        petals.append((u, v, z))
        required = witness[u] ^ witness[v] ^ (i == 0 and twisted)
        v_literal = v if required else -v
        boundary_requirements.append(int(required))
        if i == 0:
            # z = u holds exactly when the two opposite-q factors are satisfied.
            # This allows one changed literal in the main factor to twist the ring.
            q = len(coordinates) + 1
            coordinates[q] = start + 0.25 * along + 0.42 * outward
            petals.append((u, z, q))
            witness[z], witness[q] = witness[u], False
            factors.extend(((u, -z, q), (u, -z, -q)))
            perturbed_factor = len(factors)
            factors.append((u, v_literal, z))
        else:
            witness[z] = False
            factors.extend(((u, v_literal, z), (u, v_literal, -z)))

    failures = [i for i, factor in enumerate(factors) if not satisfies_nae(factor, witness)]
    if failures != ([perturbed_factor] if twisted else []):
        raise AssertionError("reference coloring does not give the predicted upper bound")
    boundary_parity = sum(boundary_requirements) % 2
    if boundary_parity != int(twisted):
        raise AssertionError("boundary is inconsistent with the requested twist")
    boundary_count = len(boundary)
    return {
        "family": "robinson_penrose", "depth": depth, "seed": seed, "twisted": twisted,
        "coordinates": {i: (point.real, point.imag) for i, point in coordinates.items()},
        "triangles": triangles, "tile_types": tile_types, "factors": factors,
        "boundary": boundary, "petals": petals, "witness": witness,
        "boundary_requirements": boundary_requirements, "boundary_parity": boundary_parity,
        "twisted_edge": boundary[0] if twisted else None,
        "perturbed_factor": perturbed_factor, "reference_violations": failures,
        "known_status": "UNSAT" if twisted else "SAT",
        "known_max_satisfied": len(factors) - len(failures),
        "mesh_vertex_count": len(vertex_ids), "mesh_edge_count": mesh_edges,
        "vertex_count": len(coordinates), "edge_count": mesh_edges + 2 * (boundary_count + 1),
        "cycle_rank": mesh_edges - len(vertex_ids) + boundary_count + 2,
    }
