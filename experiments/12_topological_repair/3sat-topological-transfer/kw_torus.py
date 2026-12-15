"""Exact zero-field pair cost spectra on flat square and triangular tori.

Four modular Kac–Ward determinants and normalized formal square roots give
the generating polynomial. CRT lifts its nonnegative coefficients to integers.
"""

from collections import defaultdict
from math import isqrt

import numpy as np


def torus_edges(width, height, *, diagonal=False):
    """List (source,target,angle,seam_mask), using angles in units of pi/4."""
    if any(type(n) is not int or n < 3 for n in (width, height)):
        raise ValueError("both periodic dimensions must be at least three")
    directions = [(1, 0, 0), (0, 1, 2)]
    if diagonal:
        directions.append((1, 1, 1))
    edges = []
    for y in range(height):
        for x in range(width):
            for dx, dy, angle in directions:
                xx, yy = x + dx, y + dy
                u, v = y*width + x, (yy % height)*width + xx % width
                seams = int(xx == width) | (int(yy == height) << 1)
                edges.append((u, v, angle, seams))
    return edges


def transition_tables(edges):
    """Represent all nonbacktracking turns with their edge and twist signs."""
    arcs = []
    outgoing = defaultdict(list)
    for u, v, direction, seams in edges:
        for source, target, angle in ((u, v, direction), (v, u, (direction + 4) % 8)):
            outgoing[source].append(len(arcs))
            arcs.append((target, angle, seams))
    rows, columns, turns, seam_masks = [], [], [], []
    for e, (target, before, seams) in enumerate(arcs):
        for f in outgoing[target]:
            if f == (e ^ 1):
                continue
            after = arcs[f][1]
            turn = ((after - before + 4) % 8) - 4
            if not -4 < turn < 4:
                raise AssertionError("a nonbacktracking turn cannot reverse direction")
            rows.append(e)
            columns.append(f)
            turns.append(turn % 16)
            seam_masks.append(seams)
    return np.array(rows), np.array(columns), turns, seam_masks


def _prime(p):
    return all(p % d for d in range(3, isqrt(p) + 1, 2))


def _moduli(degree, vertex_count):
    # Products below 2^60 fit exactly in the signed 64-bit elimination.
    start = max(998244353, degree + 1)
    p = start + (1 - start) % 16
    modulus = 1
    while modulus <= 1 << vertex_count:
        if p >= 1 << 30:
            raise ValueError("degree or CRT size exceeds the 30-bit modular backend")
        if _prime(p):
            yield p
            modulus *= p
        p += 16


def _root_of_unity(p):
    for seed in range(2, p):
        root = pow(seed, (p - 1) // 16, p)
        if pow(root, 8, p) == p - 1:
            return root
    raise AssertionError("the selected prime must have a 16th root of exact order")


def _determinant(matrix, p):
    determinant = 1
    for j in range(len(matrix)):
        candidates = np.flatnonzero(matrix[j:, j])
        if not len(candidates):
            return 0
        pivot_index = j + int(candidates[0])
        if pivot_index != j:
            matrix[[j, pivot_index]] = matrix[[pivot_index, j]]
            determinant = -determinant
        pivot = int(matrix[j,j])
        determinant = (determinant * pivot) % p
        factors = (matrix[j+1:,j] * pow(pivot, -1, p)) % p
        matrix[j+1:,j+1:] = (matrix[j+1:,j+1:] - factors[:,None]*matrix[j,j+1:]) % p
    return determinant


def _interpolate_consecutive(values, p):
    """Interpolate at s=0,1,... using the forward difference formula."""
    polynomial = [0] * len(values)
    basis = [1]
    differences = list(values)
    for j in range(len(values)):
        for k, coefficient in enumerate(basis):
            polynomial[k] = (polynomial[k] + differences[0] * coefficient) % p
        if j+1 < len(values):
            inverse = pow(j+1, -1, p)
            next_basis = [0] * (j+2)
            for k, coefficient in enumerate(basis):
                next_basis[k] = (next_basis[k] - j*inverse*coefficient) % p
                next_basis[k+1] = (next_basis[k+1] + inverse*coefficient) % p
            basis = next_basis
            differences = [(b-a) % p for a,b in zip(differences,differences[1:])]
    return polynomial


def _formal_sqrt(determinant, degree, p):
    if determinant[0] != 1:
        raise AssertionError("the determinant at t=1 must be one")
    root = [1]
    half = pow(2, -1, p)
    for k in range(1, degree+1):
        cross = sum(root[j]*root[k-j] for j in range(1,k))
        root.append((determinant[k] - cross)*half % p)
    for k, expected in enumerate(determinant):
        computed = sum(root[j]*root[k-j] for j in range(max(0,k-degree), min(k,degree)+1))
        if computed % p != expected:
            raise AssertionError("the formal square root does not square back")
    return root


def _center_to_origin(polynomial, p):
    """Compose a polynomial in s with s=t-1 by Horner evaluation."""
    result = []
    for coefficient in reversed(polynomial):
        updated = [coefficient] + [0]*len(result)
        for j, value in enumerate(result):
            updated[j] = (updated[j] - value) % p
            updated[j+1] = value
        result = updated
    return result


def _counts_mod_p(edges, preferences, degree, vertices, table, p):
    rows, columns, turns, seams = table
    zeta = _root_of_unity(p)
    phases = [pow(zeta, turn, p) for turn in turns]
    diagonal = np.arange(2*len(edges))
    half = pow(2, -1, p)
    twists = [
        np.array([phase if (mask & twist).bit_count() % 2 else -phase
                  for phase, mask in zip(phases,seams)], dtype=np.int64)
        for twist in range(4)
    ]
    values = [[1] for _ in twists]
    for s in range(1, 2*degree+1):
        t = s+1
        pows = {c: pow(t,c,p) for pair in preferences for c in pair}
        a = np.array([(pows[c0]+pows[c1])*half % p for c0,c1 in preferences]).repeat(2)
        b = np.array([(pows[c0]-pows[c1])*half % p for c0,c1 in preferences]).repeat(2)
        for phase, evaluations in zip(twists, values):
            matrix = np.zeros((len(diagonal),len(diagonal)), dtype=np.int64)
            matrix[diagonal,diagonal] = a
            matrix[rows,columns] = b[rows]*phase % p
            evaluations.append(_determinant(matrix,p))
    square_roots = [_formal_sqrt(_interpolate_consecutive(v,p),degree,p) for v in values]
    scale = pow(2,vertices,p)*half % p
    centered = [(-a+b+c+d)*scale % p for a,b,c,d in zip(*square_roots)]
    return _center_to_origin(centered,p)


def count_pair_costs(width, height, costs, *, diagonal=False):
    """Return exact counts grouped by cost, with an integer total cost offset.

    Edge keys are unordered pairs of vertex identifiers 0..width*height-1.
    The two integer costs correspond to equal and different endpoint bits.
    Missing edges have zero cost. No assignment search occurs.
    """
    edges = torus_edges(width,height,diagonal=diagonal)
    valid = {tuple(sorted((u,v))) for u,v,_,_ in edges}
    seen = {}
    for pair, values in costs.items():
        endpoints = tuple(pair)
        if len(endpoints) != 2 or any(type(v) is not int for v in endpoints):
            raise ValueError("edge endpoints must be integer lattice identifiers")
        edge = tuple(sorted(endpoints))
        if edge not in valid or edge in seen:
            raise ValueError("each supplied cost needs a distinct lattice edge")
        if len(values) != 2 or any(type(cost) is not int for cost in values):
            raise ValueError("expected two integer costs on every supplied edge")
        seen[edge] = values
    preferences = []
    offset = 0
    for u,v,_,_ in edges:
        cost0,cost1 = seen.get(tuple(sorted((u,v))), (0,0))
        floor = min(cost0,cost1)
        offset += floor
        preferences.append((cost0-floor,cost1-floor))
    vertices = width*height
    degree = sum(max(pair) for pair in preferences)
    if not degree:
        return dict(counts=[1 << vertices], offset=offset, minimum_cost=offset,
                    degree=0, moduli=[], determinant_evaluations=0)
    table = transition_tables(edges)
    modulus, counts = 1, [0]*(degree+1)
    primes = []
    for p in _moduli(2*degree,vertices):
        reduced = _counts_mod_p(edges,preferences,degree,vertices,table,p)
        inverse = pow(modulus,-1,p)
        counts = [a + modulus*((b-a)*inverse % p) for a,b in zip(counts,reduced)]
        modulus *= p
        primes.append(p)
    if sum(counts) != 1 << vertices:
        raise AssertionError("cost classes must partition all assignments")
    minimum = next(j + offset for j,count in enumerate(counts) if count)
    return dict(counts=counts, offset=offset, minimum_cost=minimum, degree=degree,
                moduli=primes, determinant_evaluations=8*degree*len(primes))


def count_nae(width, height, factors, *, diagonal=True):
    """Count all signed NAE outcomes on triangles in the specified lattice."""
    factors = [tuple(factor) for factor in factors]
    costs = defaultdict(lambda: [0,0])
    for a,b,c in factors:
        if any(type(v) is not int or not 1 <= abs(v) <= width*height for v in (a,b,c)):
            raise ValueError("NAE literals must use one-based lattice identifiers")
        if len({abs(a),abs(b),abs(c)}) != 3:
            raise ValueError("NAE factors must read three distinct lattice vertices")
        for u,v in ((a,b),(a,c),(b,c)):
            pair = tuple(sorted((abs(u)-1,abs(v)-1)))
            costs[pair][int((u<0) != (v<0))] += 1
    result = count_pair_costs(width,height,costs,diagonal=diagonal)
    counts = [0]*(len(factors)+1)
    for j,count in enumerate(result["counts"]):
        if count:
            violations, rem = divmod(result["offset"]+j-len(factors),2)
            if rem or not 0 <= violations <= len(factors):
                raise AssertionError("cost does not match any integer NAE violation count")
            counts[violations] = count
    return dict(result, violation_counts=counts, status="SAT" if counts[0] else "UNSAT",
                minimum_violations=next(j for j,count in enumerate(counts) if count))
