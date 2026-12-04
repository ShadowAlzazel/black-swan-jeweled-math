"""Exact 2-CNF decision with one arbitrary parity equation and a checked witness.

The base witness uses this experiment's binary resolution sweep.  The extra
parity step examines at most one implication closure per variable.
"""

from symbolic_boundary import binary_sweep, normalize, satisfied


def decide_one_xor(n, clauses, support, rhs):
    """Decide H and XOR(support) == rhs with a sparse original-identifier witness.

    n declares the maximum variable identifier. Only identifiers occurring in
    clauses or parity support are allocated. Repeated support entries cancel.
    """
    if type(n) is not int or n < 0:
        raise ValueError("n must be a nonnegative integer")
    if type(rhs) is not int or rhs not in (0, 1):
        raise ValueError("rhs must be zero or one")
    original = [tuple(clause) for clause in clauses]
    original_formula = normalize(original)
    if any(abs(lit) > n for clause in original for lit in clause):
        raise ValueError("clause variable outside 1..n")
    if any(len(clause) > 2 for clause in original_formula):
        raise ValueError("expected clauses of width at most two")
    original_selected = set()
    identifiers = {abs(lit) for clause in original for lit in clause}
    for variable in support:
        if type(variable) is not int or variable < 1 or variable > n:
            raise ValueError("support variable outside 1..n")
        identifiers.add(variable)
        if variable in original_selected:
            original_selected.remove(variable)
        else:
            original_selected.add(variable)
    names = sorted(identifiers)
    dense = {variable: index for index, variable in enumerate(names, 1)}
    size = len(names)
    formula = {
        frozenset(dense[abs(lit)] if lit > 0 else -dense[abs(lit)] for lit in clause)
        for clause in original_formula
    }
    selected = {dense[v] for v in original_selected}
    base, peak, pairs = binary_sweep(formula, list(range(1, size + 1)))
    result = dict(status="UNSAT", witness=None, support_size=len(selected),
                  occurring_variables=size,
                  base_peak_clauses=peak, base_candidate_resolvents=pairs,
                  closures_tested=0, closure_vertices_visited=0, reason="")
    if base is None:
        result["reason"] = "the binary clauses are inconsistent"
        return result

    def finish(witness, reason):
        sparse = {original_id: witness[index] for index, original_id in enumerate(names, 1)}
        if not satisfied(original_formula, sparse):
            raise AssertionError("witness fails a binary input clause")
        if sum(sparse[v] for v in original_selected) % 2 != rhs:
            raise AssertionError("witness fails the parity equation")
        result.update(status="SAT", witness=sparse, reason=reason)
        return result

    if sum(base[v] for v in selected) % 2 == rhs:
        return finish(base, "the base binary witness has the required parity")
    # Translate the base model to zero.  A binary clause then becomes a
    # one-way implication or a pair of variables forbidden to be one together.
    implications = [[] for _ in range(size + 1)]
    exclusions = []
    for clause in formula:
        moved = tuple(-lit if base[abs(lit)] else lit for lit in clause)
        positive = [lit for lit in moved if lit > 0]
        negative = [-lit for lit in moved if lit < 0]
        if len(positive) == 1 and len(negative) == 1:
            implications[negative[0]].append(positive[0])
        elif not positive and negative:
            exclusions.append((negative[0], negative[-1]))
        else:
            raise AssertionError("zero must satisfy every translated clause")
    for seed in range(1, size + 1):
        reached = {seed}
        stack = [seed]
        while stack:
            for successor in implications[stack.pop()]:
                if successor not in reached:
                    reached.add(successor)
                    stack.append(successor)
        result["closures_tested"] += 1
        result["closure_vertices_visited"] += len(reached)
        if len(reached & selected) % 2 == 0:
            continue
        if any(a in reached and b in reached for a, b in exclusions):
            continue
        witness = {v: base[v] != (v in reached) for v in range(1, size + 1)}
        return finish(witness, "an implication closure changes the support parity")
    result["reason"] = "every feasible implication closure has even support parity"
    return result
