"""Choose affine coordinates, then search for a small cut to binary factors.

Requires the earlier sibling directory 3sat-affine-boundary.
All asserted answers include a witness or complete finite branch exhaustion.
"""

from itertools import product
from pathlib import Path
import sys

AFFINE_DIR = Path(__file__).resolve().parent.parent / "3sat-affine-boundary"
if str(AFFINE_DIR) not in sys.path:
    sys.path.append(str(AFFINE_DIR))
from affine_sat import affine_solutions, clause_key, extract_parity, satisfies as satisfies_bits
from symbolic_boundary import binary_sweep, fold_pairs, normalize, satisfied


def chart_coordinates(forms, priority):
    """Express forms in a basis chosen from the forms themselves."""
    pivots, selected = {}, []
    for variable in priority:
        value = forms[variable]
        coordinates = 0
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                position = len(selected)
                selected.append(variable)
                pivots[pivot] = (value, coordinates ^ (1 << position))
                break
            row, encoded = pivots[pivot]
            value ^= row
            coordinates ^= encoded
    encoded_forms = {}
    for variable, value in forms.items():
        coordinates = 0
        while value:
            row, encoded = pivots[value.bit_length() - 1]
            value ^= row
            coordinates ^= encoded
        encoded_forms[variable] = coordinates
    return encoded_forms, selected


def find_cut(scopes, budget):
    """Remove at most budget coordinates so every factor has at most two left."""
    scopes = sorted(set(scopes), key=lambda scope: (-scope.bit_count(), scope))
    stack = [(0, budget)]
    visited = set()
    nodes = 0
    while stack:
        chosen, left = stack.pop()
        if chosen in visited:
            continue
        visited.add(chosen)
        nodes += 1
        remaining = [scope & ~chosen for scope in scopes]
        crowded = [scope for scope in remaining if scope.bit_count() > 2]
        if not crowded:
            return chosen, nodes
        if max(scope.bit_count() - 2 for scope in crowded) > left:
            continue
        triple = []
        value = crowded[0]
        for _ in range(3):
            bit = value & -value
            triple.append(bit)
            value ^= bit
        for bit in reversed(triple):
            stack.append((chosen | bit, left - 1))
    return None, nodes


def scope_mask(clause, forms):
    result = 0
    for literal in clause:
        result |= forms[abs(literal)]
    return result


def bits_of(mask):
    positions = []
    while mask:
        bit = mask & -mask
        mask ^= bit
        positions.append(bit.bit_length() - 1)
    return positions


def compile_binary(clauses, forms, point, fixed_mask, fixed_values):
    """Truth-table only the at most two unassigned chart bits read by each clause."""
    result = set()
    for clause in clauses:
        positions = bits_of(scope_mask(clause, forms) & ~fixed_mask)
        if len(positions) > 2:
            raise ValueError("chart cut leaves a factor wider than two")
        for values in product((False, True), repeat=len(positions)):
            state = fixed_values | sum(int(v) << i for i, v in zip(positions, values))
            true_clause = False
            for literal in clause:
                variable = abs(literal)
                value = ((point >> (variable - 1)) & 1) ^ ((forms[variable] & state).bit_count() % 2)
                if value == (literal > 0):
                    true_clause = True
                    break
            if not true_clause:
                result.add(frozenset(-(i + 1) if value else i + 1
                                     for i, value in zip(positions, values)))
    return result


def decide_affine(n, clauses, budget=0):
    if type(n) is not int or n < 0 or type(budget) is not int or budget < 0:
        raise ValueError("n and budget must be nonnegative integers")
    original = [clause_key(c, n) for c in clauses]
    used = sorted({abs(lit) for c in original for lit in c})
    indices = {variable: i + 1 for i, variable in enumerate(used)}
    clauses = [tuple(indices[abs(lit)] if lit > 0 else -indices[abs(lit)] for lit in c)
               for c in original]
    declared = n
    n = len(used)
    equations, residual = extract_parity(n, clauses)
    point, kernel, conflict = affine_solutions(n, equations)
    result = dict(status="UNKNOWN", parity_rows=len(equations), input_clauses=len(clauses),
                  declared_variables=declared, occurring_variables=n,
                  branches=0, chart_rank=None, cut=None, search_nodes=0,
                  peak_binary_clauses=0, candidate_resolvents=0, witness=None)
    if point is None:
        result.update(status="UNSAT", xor_refutation=[
            dict(variables=[v for j, v in enumerate(used) if equations[i][0] >> j & 1],
                 rhs=equations[i][1]) for i in conflict])
        return result
    residual = fold_pairs(normalize(residual))
    frequency = {}
    for clause in residual:
        for literal in clause:
            variable = abs(literal)
            frequency[variable] = frequency.get(variable, 0) + 1
    priority = sorted(frequency, key=lambda v: (-frequency[v], v))
    raw_forms = {v: sum(((direction >> (v - 1)) & 1) << j
                        for j, direction in enumerate(kernel)) for v in priority}
    forms, selected = chart_coordinates(raw_forms, priority)
    raw_scopes = [scope_mask(c, raw_forms) for c in residual]
    scopes = [scope_mask(c, forms) for c in residual]
    result.update(kernel_dimension=len(kernel), chart_rank=len(selected),
                  raw_maximum_factor_bits=max(map(int.bit_count, raw_scopes), default=0),
                  chart_maximum_factor_bits=max(map(int.bit_count, scopes), default=0))
    cut, nodes = find_cut(scopes, budget)
    result["search_nodes"] = nodes
    if cut is None:
        return result
    cut_bits = bits_of(cut)
    result["cut"] = [i + 1 for i in cut_bits]
    result["selected_original_variables"] = [used[v - 1] for v in selected]
    for values in product((False, True), repeat=len(cut_bits)):
        fixed = sum(int(v) << i for i, v in zip(cut_bits, values))
        binary = compile_binary(residual, forms, point, cut, fixed)
        order = [i + 1 for i in range(len(selected)) if not cut >> i & 1]
        assignment, peak, pairs = binary_sweep(binary, order)
        result["branches"] += 1
        result["peak_binary_clauses"] = max(result["peak_binary_clauses"], peak)
        result["candidate_resolvents"] += pairs
        if assignment is None:
            continue
        state = fixed | sum(int(value) << (i - 1) for i, value in assignment.items())
        pins = [(1 << (variable - 1),
                 ((point >> (variable - 1)) & 1) ^ ((state >> i) & 1))
                for i, variable in enumerate(selected)]
        witness, _, impossible = affine_solutions(n, equations + pins)
        if witness is None or impossible or not satisfies_bits(witness, clauses):
            raise AssertionError("affine chart failed to lift a valid witness")
        sparse_witness = {v: bool(witness >> j & 1) for j, v in enumerate(used)}
        if not satisfied(original, sparse_witness):
            raise AssertionError("sparse witness fails the original variable labels")
        result.update(status="SAT", witness=sparse_witness)
        return result
    result["status"] = "UNSAT"
    return result
