"""Exact signed-NAE transport to edge differences and graph cycle equations.

Forest components use binary resolution. Unicyclic components use the preceding
one-XOR solver. Remaining multicycle cases return UNKNOWN after a binary check.
"""

from collections import defaultdict, deque
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parent.parent / "3sat-boundary-tilings"
if str(PREVIOUS) not in sys.path:
    sys.path.append(str(PREVIOUS))
from one_xor_2sat import decide_one_xor
from symbolic_boundary import binary_sweep, normalize, satisfied


def paired_factors(n, clauses):
    """Return canonically oriented complementary pairs, or None for an unpaired CNF."""
    if type(n) is not int or n < 0:
        raise ValueError("n must be a nonnegative integer")
    clauses = [tuple(c) for c in clauses]
    if any(len(c) != 3 or any(type(v) is not int or not 1 <= abs(v) <= n for v in c)
           or len({abs(v) for v in c}) != 3 for c in clauses):
        raise ValueError("expected three distinct nonzero in-range integer literals per clause")
    cnf = {tuple(sorted(c, key=abs)) for c in clauses}
    if any(tuple(-v for v in c) not in cnf for c in cnf):
        return None
    return sorted({min(c, tuple(-v for v in c)) for c in cnf})


def transport(n, clauses):
    """Preserve the original IDs, with sparse graph structures and edge IDs from one."""
    factors = paired_factors(n, clauses)
    if factors is None:
        return None
    edges = sorted({edge for c in factors for edge in
                    ((abs(c[0]), abs(c[1])), (abs(c[1]), abs(c[2])))})
    edge_ids = {edge: i for i, edge in enumerate(edges, 1)}
    binary = []
    for a, b, c in factors:
        first = edge_ids[(abs(a), abs(b))]
        second = edge_ids[(abs(b), abs(c))]
        binary.append((first if (a < 0) == (b < 0) else -first,
                       second if (b < 0) == (c < 0) else -second))

    parent = {v: v for edge in edges for v in edge}

    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    tree = defaultdict(list)
    extra = []
    for edge, index in edge_ids.items():
        a, b = edge
        ra, rb = root(a), root(b)
        if ra == rb:
            extra.append((a, b, index))
        else:
            parent[rb] = ra
            tree[a].append((b, index))
            tree[b].append((a, index))
    components = {}
    for v in sorted(parent):
        components.setdefault(root(v), dict(vertices=[], edges=[], binary=[], cycles=[]))["vertices"].append(v)
    for (a, _), index in edge_ids.items():
        components[root(a)]["edges"].append(index)
    for c in binary:
        a = edges[abs(c[0]) - 1][0]
        components[root(a)]["binary"].append(c)
    for start, goal, closing in extra:
        queue = deque([start])
        previous = {start: None}
        while goal not in previous:
            vertex = queue.popleft()
            for neighbor, edge in tree[vertex]:
                if neighbor not in previous:
                    previous[neighbor] = (vertex, edge)
                    queue.append(neighbor)
        path = [closing]
        at = goal
        while at != start:
            at, edge = previous[at]
            path.append(edge)
        components[root(start)]["cycles"].append(sorted(path))
    return dict(factors=factors, edges=edges, edge_ids=edge_ids, tree=tree,
                components=sorted(components.values(), key=lambda c: c["vertices"]))


def decide_difference(n, clauses):
    """Decide paired strict CNF when each edge skeleton component has at most one cycle."""
    original = [tuple(c) for c in clauses]
    data = transport(n, original)
    result = dict(status="UNKNOWN", witness=None, components=[], factors=0,
                  graph_edges=0, maximum_cycle_rank=0, reason="")
    if data is None:
        result["reason"] = "the input contains an unpaired clause"
        return result
    result["factors"] = len(data["factors"])
    result["graph_edges"] = len(data["edges"])
    edge_values = {}
    unresolved = False
    for component in data["components"]:
        rank = len(component["cycles"])
        result["maximum_cycle_rank"] = max(result["maximum_cycle_rank"], rank)
        formula = normalize(component["binary"])
        values, peak, pairs = binary_sweep(formula, component["edges"])
        record = dict(vertices=len(component["vertices"]), edges=len(component["edges"]),
                      cycle_rank=rank, binary_clauses=len(formula),
                      peak_binary_clauses=peak, candidate_resolvents=pairs,
                      closures_tested=0, status="SAT")
        if values is None:
            record["status"] = "UNSAT"
        elif rank == 1:
            parity = decide_one_xor(len(data["edges"]), component["binary"],
                                    component["cycles"][0], 0)
            record["status"] = parity["status"]
            record["closures_tested"] = parity["closures_tested"]
            values = parity["witness"]
        elif rank > 1:
            record["status"] = "UNKNOWN"
            unresolved = True
        result["components"].append(record)
        if record["status"] == "UNSAT":
            result.update(status="UNSAT", reason="a transported component is inconsistent")
            return result
        if values is not None:
            edge_values.update(values)
    if unresolved:
        result["reason"] = "a binary-consistent component has multiple independent cycles"
        return result
    witness = {}
    for component in data["components"]:
        start = component["vertices"][0]
        witness[start] = False
        stack = [start]
        while stack:
            vertex = stack.pop()
            for neighbor, edge in data["tree"][vertex]:
                if neighbor not in witness:
                    witness[neighbor] = witness[vertex] != edge_values[edge]
                    stack.append(neighbor)
    for (a, b), edge in data["edge_ids"].items():
        if (witness[a] != witness[b]) != edge_values[edge]:
            raise AssertionError("transported edge labels do not lift around a cycle")
    if not satisfied(original, witness):
        raise AssertionError("lifted difference witness fails an original clause")
    result.update(status="SAT", witness=witness, reason="all transported components have exact lifts")
    return result
