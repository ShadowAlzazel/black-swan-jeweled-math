#!/usr/bin/env python3
"""Exact model counting for strict 3-CNF with explicit parity blocks.

Variables are numbered 1..n. A negative literal denotes negation. Integer bit
j represents variable j+1. Library entry point: count_models(n, clauses).
"""
from collections import defaultdict
from itertools import combinations


def clause_key(clause, n):
    values = tuple(clause)
    if len(values) != 3 or any(type(v) is not int or not 1 <= abs(v) <= n for v in values):
        raise ValueError("Use three nonzero integer literals in range per clause")
    if len({abs(v) for v in values}) != 3:
        raise ValueError("This experiment requires three distinct variables per clause")
    return tuple(sorted(values, key=abs))


def pattern_clause(support, pattern):
    """The unique clause on support falsified by this little-endian bit pattern."""
    return tuple(-v if (pattern >> i) & 1 else v for i, v in enumerate(support))


def parity_block(support, rhs):
    return [pattern_clause(support, p) for p in range(8) if p.bit_count() % 2 != rhs]


def extract_parity(n, clauses):
    groups = defaultdict(set)
    for clause in clauses:
        key = clause_key(clause, n)
        support = tuple(abs(v) for v in key)
        groups[support].add(sum((v < 0) << i for i, v in enumerate(key)))
    equations, remaining = [], []
    for support, forbidden in sorted(groups.items()):
        mask = sum(1 << (v - 1) for v in support)
        for rhs in (0, 1):
            block = {p for p in range(8) if p.bit_count() % 2 != rhs}
            if block <= forbidden:
                equations.append((mask, rhs))
                forbidden = forbidden - block
        remaining.extend(pattern_clause(support, p) for p in sorted(forbidden))
    return equations, remaining


def affine_solutions(n, equations):
    """Return a particular assignment and kernel basis, or rows proving 0=1."""
    rows = [[mask, rhs, 1 << i] for i, (mask, rhs) in enumerate(equations)]
    pivots = []
    for j in range(n):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(rows)) if (rows[i][0] >> j) & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        a, b, origins = rows[rank]
        for i, row in enumerate(rows):
            if i != rank and (row[0] >> j) & 1:
                row[0] ^= a
                row[1] ^= b
                row[2] ^= origins
        pivots.append(j)
    for mask, rhs, origins in rows:
        if mask == 0 and rhs:
            selected = [i for i in range(len(equations)) if (origins >> i) & 1]
            lhs, charge = 0, 0
            for i in selected:
                lhs ^= equations[i][0]
                charge ^= equations[i][1]
            assert (lhs, charge) == (0, 1)
            return None, [], selected
    point = sum(row[1] << j for j, row in zip(pivots, rows))
    free = sorted(set(range(n)) - set(pivots))
    basis = []
    for j in free:
        direction = 1 << j
        for pivot, row in zip(pivots, rows):
            if (row[0] >> j) & 1:
                direction |= 1 << pivot
        basis.append(direction)
    return point, basis, []


def projected_generators(basis, visible_mask):
    """Lift one independent set of projected directions back to full assignments."""
    pivots, lifts = {}, []
    for direction in basis:
        reduced = direction & visible_mask
        while reduced:
            pivot = reduced.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = reduced
                lifts.append(direction)
                break
            reduced ^= pivots[pivot]
    return lifts


def satisfies(bits, clauses):
    return all(any(((bits >> (abs(v) - 1)) & 1) == (v > 0) for v in clause) for clause in clauses)


def count_models(n, clauses, rank_limit=20):
    if type(n) is not int or n < 0 or type(rank_limit) is not int or rank_limit < 0:
        raise ValueError("n and rank_limit must be nonnegative integers")
    clauses = [clause_key(c, n) for c in clauses]
    equations, remaining = extract_parity(n, clauses)
    point, basis, conflict = affine_solutions(n, equations)
    summary = dict(variables=n, input_clauses=len(clauses), parity_equations=len(equations),
                   residual_clauses=len(remaining), representatives_examined=0)
    if point is None:
        return dict(summary, status="UNSAT", count=0, witness=None, residual_rank=None,
                    xor_refutation=[{"mask":equations[i][0], "rhs":equations[i][1]} for i in conflict])
    visible = {abs(v) for c in remaining for v in c}
    lifts = projected_generators(basis, sum(1 << (v-1) for v in visible))
    r = len(lifts)
    summary.update(kernel_dimension=len(basis), residual_rank=r, lifts_per_representative=1 << (len(basis)-r))
    if r > rank_limit:
        return dict(summary, status="UNKNOWN", count=None, witness=None)
    valid = 0
    witness = None
    assignment = point
    for i in range(1 << r):
        if i:
            assignment ^= lifts[(i & -i).bit_length() - 1]  # reflected Gray code
        if satisfies(assignment, remaining):
            valid += 1
            if witness is None:
                witness = assignment
    assert witness is None or satisfies(witness, clauses)
    count = valid * summary["lifts_per_representative"]
    return dict(summary, representatives_examined=1 << r, valid_representatives=valid,
                status="SAT" if count else "UNSAT", count=count, witness=witness)


def graph_formula(edges, charges):
    incidence = [[] for _ in charges]
    for variable, (u, v) in enumerate(edges, start=1):
        incidence[u].append(variable)
        incidence[v].append(variable)
    if any(len(support) != 3 for support in incidence):
        raise ValueError("Use a cubic graph for strict 3-CNF")
    return [clause for support, rhs in zip(incidence, charges) for clause in parity_block(support, rhs)]


def signed_gram(n, clauses):
    gram = [[0] * n for _ in range(n)]
    for clause in clauses:
        for a in clause:
            for b in clause:
                gram[abs(a)-1][abs(b)-1] += 1 if (a > 0) == (b > 0) else -1
    return gram


def tetrahedron(charges):
    return graph_formula(list(combinations(range(4), 2)), charges)


def residual_components(clauses):
    """Partition clauses by shared variables before checking affine independence."""
    parent = {}
    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    for clause in clauses:
        first = abs(clause[0])
        for literal in clause:
            v = abs(literal)
            parent.setdefault(v, v)
            parent[root(v)] = root(first)
    groups = defaultdict(list)
    for clause in clauses:
        groups[root(abs(clause[0]))].append(clause)
    return list(groups.values())


def count_by_components(n, clauses, rank_limit=20):
    """Factor residual counts only after certifying that the joint image splits."""
    if type(n) is not int or n < 0 or type(rank_limit) is not int or rank_limit < 0:
        raise ValueError("n and rank_limit must be nonnegative integers")
    clauses = [clause_key(c, n) for c in clauses]
    equations, remaining = extract_parity(n, clauses)
    point, basis, conflict = affine_solutions(n, equations)
    if conflict:
        return dict(count_models(n, clauses, rank_limit), mode="core_refutation")
    groups = residual_components(remaining)
    scopes = [{abs(v) for c in group for v in c} for group in groups]
    masks = [sum(1 << (v-1) for v in scope) for scope in scopes]
    directions = [projected_generators(basis, mask) for mask in masks]
    ranks = [len(ds) for ds in directions]
    joint_rank = len(projected_generators(basis, sum(masks)))  # scopes are disjoint
    if joint_rank != sum(ranks):
        return dict(count_models(n, clauses, rank_limit), mode="correlated_joint_image",
                    component_ranks=ranks, joint_rank=joint_rank)
    report = dict(mode="independent_images", component_ranks=ranks, joint_rank=joint_rank,
                  representatives_examined=0, lifts_per_tuple=1 << (len(basis)-joint_rank))
    if any(r > rank_limit for r in ranks):
        return dict(report, status="UNKNOWN", count=None, witness=None)
    multiplicity = report["lifts_per_tuple"]
    pins = []
    for group, scope, lifts in zip(groups, scopes, directions):
        local_count = 0
        local_witness = None
        bits = point
        for i in range(1 << len(lifts)):
            if i:
                bits ^= lifts[(i & -i).bit_length() - 1]
            if satisfies(bits, group):
                local_count += 1
                if local_witness is None:
                    local_witness = bits
        report["representatives_examined"] += 1 << len(lifts)
        if not local_count:
            return dict(report, status="UNSAT", count=0, witness=None)
        multiplicity *= local_count
        pins.extend((1 << (v-1), (local_witness >> (v-1)) & 1) for v in sorted(scope))
    witness, _, conflict = affine_solutions(n, equations+pins)
    assert not conflict and witness is not None and satisfies(witness, clauses)
    return dict(report, status="SAT", count=multiplicity, witness=witness)


def read_dimacs(path):
    """Load a DIMACS CNF in the documented strict-three-literal input class."""
    header, clauses, pending = None, [], []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("c"):
            continue
        if line.startswith("p"):
            fields = line.split()
            if header is not None or len(fields) != 4 or fields[:2] != ["p", "cnf"]:
                raise ValueError("Expected a single p cnf header")
            header = tuple(map(int, fields[2:]))
            if min(header) < 0:
                raise ValueError("Negative size in DIMACS header")
            continue
        if header is None:
            raise ValueError("Missing DIMACS header before clauses")
        for literal in map(int, line.split()):
            if literal:
                pending.append(literal)
            else:
                clauses.append(clause_key(pending, header[0]))
                pending = []
    if header is None or pending or len(clauses) != header[1]:
        raise ValueError("Unterminated clause or missing/mismatched DIMACS header")
    return header[0], clauses


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cnf", type=Path)
    parser.add_argument("--rank-limit", type=int, default=20)
    args = parser.parse_args()
    try:
        n, clauses = read_dimacs(args.cnf)
        print(json.dumps(count_by_components(n, clauses, args.rank_limit), indent=2))
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")
