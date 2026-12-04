"""Decide binary clauses with parity rows by enumerating unions of closures."""

from itertools import combinations
from pathlib import Path
import sys

TILINGS = Path(__file__).resolve().parent.parent / "3sat-boundary-tilings"
if str(TILINGS) not in sys.path:
    sys.path.append(str(TILINGS))
from symbolic_boundary import binary_sweep, normalize, satisfied


def row_basis(rows):
    """Reduce an augmented binary system, retaining source rows for conflicts."""
    pivots = {}
    conflict = None
    for index, (mask, charge) in enumerate(rows):
        origins = 1 << index
        while mask:
            pivot = mask.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = mask, charge, origins
                break
            old_mask, old_charge, old_origins = pivots[pivot]
            mask ^= old_mask
            charge ^= old_charge
            origins ^= old_origins
        else:
            if charge and conflict is None:
                conflict = [i for i in range(len(rows)) if origins >> i & 1]
    return [(mask, charge) for mask, charge, _ in pivots.values()], conflict


def principal_closures(implications, exclusions):
    """Every individually feasible reachability set, stored as a unique bit mask."""
    closures = set()
    for index in range(len(implications)):
        reached = 1 << index
        pending = [index]
        while pending:
            for target in implications[pending.pop()]:
                bit = 1 << target
                if not reached & bit:
                    reached |= bit
                    pending.append(target)
        if not any(reached & forbidden == forbidden for forbidden in exclusions):
            closures.add(reached)
    return sorted(closures)


def decide_closures(n, clauses, equations, rank_limit=8, candidate_limit=500_000):
    """Decide 2-CNF with equations (variable support, RHS).

    n bounds input identifiers. The sparse witness covers occurring identifiers.
    Repeated row indices cancel. None disables the corresponding search cap.
    Simple polynomial preprocessing can settle cases above either cap.
    """
    if type(n) is not int or n < 0:
        raise ValueError("n must be a nonnegative integer")
    for cap in (rank_limit, candidate_limit):
        if cap is not None and (type(cap) is not int or cap < 0):
            raise ValueError("search caps must be nonnegative integers or None")
    original = [tuple(clause) for clause in clauses]
    formula = normalize(original)
    if any(abs(lit) > n for clause in original for lit in clause):
        raise ValueError("clause variable outside 1..n")
    if any(len(clause) > 2 for clause in formula):
        raise ValueError("expected normalized clauses of width at most two")
    identifiers = {abs(lit) for clause in original for lit in clause}
    supplied = []
    for raw_support, charge in equations:
        support = tuple(raw_support)
        if type(charge) is not int or charge not in (0, 1):
            raise ValueError("parity right side must be zero or one")
        if any(type(variable) is not int or not 1 <= variable <= n for variable in support):
            raise ValueError("parity variable outside 1..n")
        identifiers.update(support)
        supplied.append((support, charge))
    names = sorted(identifiers)
    positions = {variable: index for index, variable in enumerate(names)}
    rows = []
    for support, charge in supplied:
        mask = 0
        for variable in support:
            mask ^= 1 << positions[variable]
        rows.append((mask, charge))
    basis, conflict = row_basis(rows)
    rank = len(basis)
    report = dict(status="UNKNOWN", witness=None, parity_rank=rank, equations=len(rows),
                  occurring_variables=len(names), rank_limit=rank_limit,
                  candidate_limit=candidate_limit, unique_feasible_closures=None,
                  candidates_checked=0, witness_closures=None, reason="")
    if conflict is not None:
        contradiction_mask, contradiction_charge = 0, 0
        for index in conflict:
            mask, charge = rows[index]
            contradiction_mask ^= mask
            contradiction_charge ^= charge
        if (contradiction_mask, contradiction_charge) != (0, 1):
            raise AssertionError("parity refutation does not imply 0 = 1")
        report.update(status="UNSAT", reason="parity rows contradict",
                      conflicting_row_indices=conflict)
        return report
    base, peak, pairs = binary_sweep(formula, names)
    report.update(base_peak_clauses=peak, base_candidate_resolvents=pairs)
    if base is None:
        report.update(status="UNSAT", reason="binary clauses contradict")
        return report
    base_mask = sum(1 << positions[v] for v, value in base.items() if value)

    def finish(changed, count):
        model_mask = base_mask ^ changed
        witness = {v: bool(model_mask >> i & 1) for i, v in enumerate(names)}
        if not satisfied(original, witness):
            raise AssertionError("union witness fails an original clause")
        if any((model_mask & mask).bit_count() % 2 != rhs for mask, rhs in rows):
            raise AssertionError("union witness fails an original parity row")
        report.update(status="SAT", witness=witness, witness_closures=count,
                      reason="a feasible closure union has the required syndrome")
        return report

    residual = [(mask, rhs ^ ((base_mask & mask).bit_count() % 2)) for mask, rhs in basis]
    if all(rhs == 0 for _, rhs in residual):
        return finish(0, 0)
    if rank_limit is not None and rank > rank_limit:
        report["reason"] = "parity rank exceeds the search cap"
        return report
    # Translate by a binary model. Zero satisfies each new clause.
    implications = [[] for _ in names]
    exclusions = set()
    for clause in formula:
        moved = tuple(-lit if base[abs(lit)] else lit for lit in clause)
        positive = [positions[lit] for lit in moved if lit > 0]
        negative = [positions[-lit] for lit in moved if lit < 0]
        if len(positive) == len(negative) == 1:
            implications[negative[0]].append(positive[0])
        elif not positive and negative:
            exclusions.add(sum(1 << i for i in negative))
        else:
            raise AssertionError("translated clauses must accept zero")
    closures = principal_closures(implications, exclusions)
    report["unique_feasible_closures"] = len(closures)
    for count in range(1, min(rank, len(closures)) + 1):
        for family in combinations(closures, count):
            if candidate_limit is not None and report["candidates_checked"] >= candidate_limit:
                report["reason"] = "closure combination cap reached"
                return report
            report["candidates_checked"] += 1
            changed = 0
            for closure in family:
                changed |= closure
            if any(changed & forbidden == forbidden for forbidden in exclusions):
                continue
            if all((changed & mask).bit_count() % 2 == rhs for mask, rhs in residual):
                return finish(changed, count)
    report.update(status="UNSAT", reason="every feasible closure union within the rank bound was ruled out")
    return report
