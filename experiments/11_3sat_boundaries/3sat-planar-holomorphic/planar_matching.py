"""Exact integer optimization of signed pair costs via planar dual matching."""

from collections import defaultdict
from heapq import heappop, heappush
from itertools import combinations

import networkx as nx


def _faces(embedding):
    """List facial walks and index the face on each oriented edge."""
    faces, owner = [], {}
    for vertex in sorted(embedding):
        for neighbor in embedding.neighbors_cw_order(vertex):
            if (vertex, neighbor) in owner:
                continue
            boundary = embedding.traverse_face(vertex, neighbor)
            face = len(faces)
            for u, v in zip(boundary, boundary[1:] + boundary[:1]):
                owner[u, v] = face
            faces.append(boundary)
    return faces, owner


def _distances(dual, source):
    distances = {source: 0}
    previous = {}
    queue = [(0, source)]
    while queue:
        cost, current = heappop(queue)
        if cost != distances[current]:
            continue
        for neighbor, weight, edge in dual[current]:
            candidate = cost + weight
            if neighbor not in distances or candidate < distances[neighbor]:
                distances[neighbor] = candidate
                previous[neighbor] = current, edge
                heappush(queue, (candidate, neighbor))
    return distances, previous


def _repairs(dual, odd_faces, components):
    """Match odd faces in each component and XOR the corresponding dual paths."""
    repairs = set()
    paths = []
    groups = defaultdict(list)
    for face in odd_faces:
        groups[components[face]].append(face)
    for odd in groups.values():
        if len(odd) % 2:
            raise AssertionError("each planar component must have even total face parity")
        metric = nx.Graph()
        metric.add_nodes_from(odd)
        trees = {}
        for i, source in enumerate(odd[:-1]):
            distances, trees[source] = _distances(dual, source)
            for target in odd[i + 1:]:
                metric.add_edge(source, target, weight=distances[target])
        matching = sorted(tuple(sorted(pair)) for pair in nx.min_weight_matching(metric))
        if len(matching) * 2 != len(odd):
            raise AssertionError("the metric closure must have a perfect matching")
        for source, target in matching:
            previous = trees[source]
            face_path = [target]
            edges = []
            while face_path[-1] != source:
                prior, edge = previous[face_path[-1]]
                face_path.append(prior)
                edges.append(edge)
            repairs.symmetric_difference_update(edges)
            paths.append(dict(face_ids=list(reversed(face_path)),
                              edges=[list(e) for e in reversed(edges)],
                              cost=metric[source][target]["weight"]))
    return repairs, paths


def solve_pairs(costs, constant=0, variables=()):
    """Minimize constant + sum(costs[u,v][x[u] XOR x[v]]) over Boolean x.

    Pair endpoints and extra variable labels are positive integers. Pair costs
    and the constant are integers. Reversed copies of a pair are summed.
    Constants are extracted before testing planarity of the active support.
    """
    if type(constant) is not int:
        raise ValueError("constant must be an integer")
    variables = list(variables)
    if any(type(v) is not int or v <= 0 for v in variables):
        raise ValueError("variable identifiers must be positive integers")
    names = set(variables)
    aggregated = {}
    for (u, v), pair in costs.items():
        if any(type(j) is not int or j <= 0 for j in (u, v)) or u == v:
            raise ValueError("pair endpoints must be distinct positive integers")
        if len(pair) != 2 or any(type(cost) is not int for cost in pair):
            raise ValueError("each pair needs two integer costs")
        key = (min(u, v), max(u, v))
        equal, different = aggregated.get(key, (0, 0))
        aggregated[key] = equal + pair[0], different + pair[1]
        names.update(key)
    base = constant
    active = {}
    for edge, (equal, different) in sorted(aggregated.items()):
        base += min(equal, different)
        if equal != different:
            active[edge] = (int(different < equal), abs(equal - different))
    graph = nx.Graph()
    graph.add_nodes_from(sorted(names))
    graph.add_edges_from(active)
    planar, embedding = nx.check_planarity(graph)
    summary = dict(status="NONPLANAR", planar=planar, variables=sorted(names),
                   input_pairs=len(aggregated), canceled_pairs=len(aggregated) - len(active),
                   base_cost=base, minimum_cost=None, repair_cost=None, witness=None,
                   active_edges=[dict(vertices=list(e), preferred=p, weight=w)
                                 for e, (p, w) in active.items()],
                   odd_faces=[], faces=[], repair_edges=[], dual_paths=[], cycle_rank=None)
    if not planar:
        return summary

    component_labels = {}
    connected = sorted((sorted(c) for c in nx.connected_components(graph)), key=lambda c: c[0])
    for component, group in enumerate(connected):
        component_labels.update(dict.fromkeys(group, component))
    faces, face_owner = _faces(embedding)
    components = [component_labels[boundary[0]] for boundary in faces]
    dual = [[] for _ in faces]
    parity = [0] * len(faces)
    for edge, (preferred, weight) in active.items():
        u, v = edge
        left, right = face_owner[u, v], face_owner[v, u]
        if left == right:
            continue
        parity[left] ^= preferred
        parity[right] ^= preferred
        dual[left].append((right, weight, edge))
        dual[right].append((left, weight, edge))
    odd = [i for i, value in enumerate(parity) if value]
    repairs, paths = _repairs(dual, odd, components)
    repair_cost = sum(active[edge][1] for edge in repairs)
    if repair_cost != sum(path["cost"] for path in paths):
        raise AssertionError("repair weight and optimal matching weight disagree")

    witness = {}
    for group in connected:
        witness[group[0]] = 0
        stack = [group[0]]
        while stack:
            u = stack.pop()
            for v in graph[u]:
                edge = (min(u, v), max(u, v))
                expected = witness[u] ^ active[edge][0] ^ (edge in repairs)
                if v in witness:
                    if witness[v] != expected:
                        raise AssertionError("a repaired edge fails to lift")
                else:
                    witness[v] = expected
                    stack.append(v)
    exact_cost = constant + sum(pair[witness[u] ^ witness[v]]
                                for (u, v), pair in aggregated.items())
    if exact_cost != base + repair_cost:
        raise AssertionError("lifted witness cost must equal dual objective")
    summary.update(status="OPTIMAL", minimum_cost=exact_cost, repair_cost=repair_cost,
                   witness=witness, cycle_rank=len(active) - len(names) + len(connected),
                   faces=[dict(id=i, vertices=boundary, component=components[i], odd=bool(parity[i]))
                          for i, boundary in enumerate(faces)],
                   odd_faces=odd, repair_edges=[list(edge) for edge in sorted(repairs)],
                   dual_paths=paths)
    return summary


def solve_nae(factors):
    """Solve signed, three-distinct-variable NAE by exact equal-pair penalties."""
    factors = [tuple(factor) for factor in factors]
    names = set()
    costs = defaultdict(lambda: [0, 0])
    for triple in factors:
        if (len(triple) != 3 or any(type(lit) is not int or lit == 0 for lit in triple)
                or len({abs(lit) for lit in triple}) != 3):
            raise ValueError("NAE factors require three signed literals on distinct variables")
        names.update(map(abs, triple))
        for first, second in combinations(triple, 2):
            u, v = sorted((abs(first), abs(second)))
            equal_penalty_index = int((first < 0) != (second < 0))
            costs[u, v][equal_penalty_index] += 1
    result = solve_pairs(costs, variables=names)
    result.update(factors=len(factors), minimum_violations=None, maximum_satisfied=None)
    if result["status"] == "OPTIMAL":
        witness = result["witness"]
        violations = sum(len({witness[abs(v)] ^ (v < 0) for v in triple}) == 1
                         for triple in factors)
        if result["minimum_cost"] != len(factors) + 2 * violations:
            raise AssertionError("pair penalties must recover the original NAE objective")
        result.update(status="UNSAT" if violations else "SAT", minimum_violations=violations,
                      maximum_satisfied=len(factors) - violations)
    return result
