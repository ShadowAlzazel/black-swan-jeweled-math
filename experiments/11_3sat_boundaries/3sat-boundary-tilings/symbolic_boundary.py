"""Decision via exact existential projections. Literals are signed nonzero integers."""

from itertools import product


def normalize(clauses):
    result = set()
    for raw in clauses:
        literals = tuple(raw)
        if any(type(lit) is not int or lit == 0 for lit in literals):
            raise ValueError("literals must be nonzero integers")
        clause = frozenset(literals)
        if not any(-lit in clause for lit in clause):
            result.add(clause)
    return result


def fold_pairs(formula):
    """(D or v) and (D or not v) equals D. Fold matching triples simultaneously."""
    short = {c for c in formula if len(c) < 3}
    triples = formula - short
    for clause in triples:
        for lit in clause:
            tail = clause - {lit}
            if tail | {-lit} in triples:
                short.add(tail)
    if frozenset() in short:
        return {frozenset()}
    # Every shorter subsumer of a triple is a unit or one of its three pairs.
    return short | {
        c for c in triples
        if not any(frozenset({lit}) in short or c - {lit} in short for lit in c)
    }


def restrict(formula, values):
    reduced = set()
    for clause in formula:
        if any(abs(lit) in values and values[abs(lit)] == (lit > 0) for lit in clause):
            continue
        reduced.add(frozenset(lit for lit in clause if abs(lit) not in values))
    return reduced


def satisfied(formula, values):
    return all(any(values[abs(lit)] == (lit > 0) for lit in c) for c in formula)


def selector_encoding(clauses):
    """Convert strict 3-CNF to disjoint odd-parity triples and binary implications."""
    clauses = [tuple(c) for c in clauses]
    if any(len(c) != 3 or any(type(v) is not int or v == 0 for v in c)
           or len({abs(v) for v in c}) != 3 for c in clauses):
        raise ValueError("selector encoding expects three distinct variables per clause")
    fresh = 1 + max((abs(lit) for clause in clauses for lit in clause), default=0)
    odd_triples, binary = [], []
    for clause in clauses:
        selectors = (fresh, fresh + 1, fresh + 2)
        odd_triples.append(selectors)
        binary.extend((-s, lit) for s, lit in zip(selectors, clause))
        fresh += 3
    return odd_triples, binary


def eliminate(formula, variable):
    """Return the existential projection, its positive tails and candidate pair count."""
    positive, negative, kept = [], [], set()
    for clause in formula:
        if variable in clause:
            positive.append(clause - {variable})
        elif -variable in clause:
            negative.append(clause - {-variable})
        else:
            kept.add(clause)
    for left in positive:
        for right in negative:
            if not any(-lit in right for lit in left):
                kept.add(left | right)
    if frozenset() in kept:
        kept = {frozenset()}
    return kept, positive, len(positive) * len(negative)


def find_hit_set(formula, budget):
    """Cover all ternary scopes using at most budget variables."""
    scopes = sorted({tuple(sorted(abs(lit) for lit in c)) for c in formula if len(c) == 3})
    stack = [((), scopes)]
    nodes = 0
    while stack:
        chosen, remaining = stack.pop()
        nodes += 1
        if not remaining:
            return chosen, nodes
        # Each disjoint triple needs its own chosen variable.
        occupied = set()
        packing = 0
        for scope in remaining:
            if occupied.isdisjoint(scope):
                occupied.update(scope)
                packing += 1
        if len(chosen) + packing > budget:
            continue
        for variable in reversed(remaining[0]):
            rest = [scope for scope in remaining if variable not in scope]
            stack.append((chosen + (variable,), rest))
    return None, nodes


def binary_sweep(formula, order):
    """Decide a 2-CNF and reconstruct one witness in reverse elimination order."""
    if any(len(c) > 2 for c in formula):
        raise ValueError("binary_sweep requires a 2-CNF")
    peak = len(formula)
    pairs = 0
    history = []
    for variable in order:
        if not formula or frozenset() in formula:
            break
        formula, positive, candidates = eliminate(formula, variable)
        history.append((variable, positive))
        peak = max(peak, len(formula))
        pairs += candidates
    if frozenset() in formula:
        return None, peak, pairs
    if formula:
        raise ValueError("order did not eliminate every remaining variable")
    values = dict.fromkeys(order, False)
    for variable, positive in reversed(history):
        values[variable] = any(not satisfied([tail], values) for tail in positive)
    return values, peak, pairs


def decide(clauses, budget=0, order=None):
    """Return SAT, UNSAT, or UNKNOWN when the hitting-set budget is insufficient."""
    if type(budget) is not int or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    original = [tuple(clause) for clause in clauses]
    formula = normalize(original)
    if any(len(c) > 3 for c in formula):
        raise ValueError("expected clauses of width at most three")
    variables = {abs(lit) for clause in original for lit in clause}
    order = sorted(variables) if order is None else list(order)
    if len(order) != len(variables) or set(order) != variables:
        raise ValueError("order must permute the variables occurring in the input")
    formula = fold_pairs(formula)
    chosen, nodes = find_hit_set(formula, budget)
    result = dict(status="UNKNOWN", hit_set=chosen, search_nodes=nodes, branches=0,
                  peak_binary_clauses=0, candidate_resolvents=0, witness=None)
    if chosen is None:
        return result
    for bits in product((False, True), repeat=len(chosen)):
        fixed = dict(zip(chosen, bits))
        reduced = restrict(formula, fixed)
        active = {abs(lit) for c in reduced for lit in c}
        branch_order = [v for v in order if v in active]
        witness, peak, pairs = binary_sweep(reduced, branch_order)
        result["branches"] += 1
        result["peak_binary_clauses"] = max(result["peak_binary_clauses"], peak)
        result["candidate_resolvents"] += pairs
        if witness is not None:
            values = dict.fromkeys(order, False)
            values.update(fixed)
            values.update(witness)
            if not satisfied(original, values):
                raise AssertionError("reconstructed witness fails an input clause")
            result.update(status="SAT", witness=values)
            return result
    result["status"] = "UNSAT"
    return result
