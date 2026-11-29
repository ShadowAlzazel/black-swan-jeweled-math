"""Independent finite audit of boundary counts and cyclotomic realizability.

Uses elementary truth tables, Newton/Ramanujan cyclotomic coefficients,
direct polynomial division, and a separate translation-cover enumeration.
No saved UNKNOWN result is upgraded to a theorem of unsatisfiability.
"""
from __future__ import annotations

from collections import Counter
import cmath
from functools import lru_cache
import importlib.util
import itertools
import json
import math
from pathlib import Path
import random
import time

HERE = Path(__file__).resolve().parent


def load_module(name):
    spec = importlib.util.spec_from_file_location('audit_' + name, HERE / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def accepts(clauses, state):
    return all(any(bool(state & (1 << (abs(lit) - 1))) == (lit > 0)
                   for lit in clause) for clause in clauses)


def truth_count(n, clauses):
    return sum(accepts(clauses, state) for state in range(1 << n))


def audit_boundary():
    source = load_module('boundary_dp')
    rng = random.Random(10102026)
    formulas = [(0, []), (0, [[]]), (3, []), (3, [[1, -1], [2, 2]]),
                (4, [[1, 2], [-1, -2], [3, 4], [-3, -4]]),
                (3, [[1, 1], [-1]]), (4, [[], [1, 2, 3]])]
    for n in range(1, 13):
        for repeat in range(8):
            clauses = []
            for _ in range(rng.randrange(4 * n + 1)):
                if n >= 3 and repeat % 2 == 0:
                    variables = rng.sample(range(1, n + 1), 3)
                else:
                    variables = [rng.randrange(1, n + 1)
                                 for _ in range(rng.randrange(1, min(5, n + 2)))]
                clauses.append([v if rng.getrandbits(1) else -v for v in variables])
            if repeat == 7:
                clauses.append([])
            formulas.append((n, clauses))
    exact_runs = witnesses = capped_checks = 0
    for n, clauses in formulas:
        expected = truth_count(n, clauses)
        shuffled = list(range(1, n + 1)); rng.shuffle(shuffled)
        for order in (list(range(1, n + 1)), list(range(n, 0, -1)), shuffled):
            result = source.frontier_count(n, clauses, order, state_cap=None)
            assert result['count'] == expected
            assert result['status'] == ('SAT' if expected else 'UNSAT')
            assert result['count_decimal'] == str(expected)
            if result['witness'] is not None:
                witness = result['witness']
                assert len(witness) == n
                assert accepts(clauses, sum(int(bit) << i for i, bit in enumerate(witness)))
                witnesses += 1
            else:
                assert expected == 0
            for step in result['trace']:
                assert step['states'] <= 1 << step['frontier_size']
                if step['partial_assignments_decimal'] is not None:
                    assert int(step['partial_assignments_decimal']) <= 1 << step['step']
            exact_runs += 1
        for cap in (1, 2, 4):
            result = source.frontier_count(n, clauses, shuffled, state_cap=cap)
            if result['status'] == 'UNKNOWN':
                assert result['count'] is None and result['count_decimal'] is None
                assert result['witness'] is None
            else:
                assert result['count'] == expected
            capped_checks += 1
    capped = source.frontier_count(4, [[1, 4], [2, 4], [3, 4]], [1, 2, 3, 4], state_cap=1)
    assert capped['status'] == 'UNKNOWN' and capped['count'] is None
    invalid = [lambda: source.frontier_count(-1, []),
               lambda: source.frontier_count(2, [[0]]),
               lambda: source.frontier_count(2, [[3]]),
               lambda: source.frontier_count(2, [], [1, 1]),
               lambda: source.frontier_count(2, [], state_cap=0)]
    for call in invalid:
        try:
            call()
        except ValueError:
            pass
        else:
            raise AssertionError('invalid frontier input accepted')
    saved = json.loads((HERE / 'boundary_results.json').read_text())
    instances = {row['id']: row for row in saved['dataset']}
    replays = 0
    for row in saved['runs']:
        item = instances[row['instance']]
        actual = source.frontier_count(item['n'], item['clauses'], row['order'],
                                       state_cap=saved['protocol']['state_cap'])
        for key in ('status', 'count', 'count_decimal', 'trace', 'stats'):
            assert actual[key] == row[key]
        if actual['status'] == 'UNKNOWN':
            assert row['witness'] is None and row['count'] is None
        if row['witness'] is not None:
            state = sum(int(bit) << i for i, bit in enumerate(row['witness']))
            assert accepts(item['clauses'], state)
        replays += 1
    return dict(independent_truth_table_formulas=len(formulas), exact_order_checks=exact_runs,
                checked_witnesses=witnesses, capped_truth_table_checks=capped_checks,
                explicit_cap_is_UNKNOWN=True, invalid_input_checks=len(invalid),
                saved_run_replays=replays,
                width_scope='Linear-order live boundary, not elimination treewidth.')


def divisors_ref(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    count, p = 0, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            count += 1
        p += 1
    return (-1) ** (count + int(n > 1))


def totient(n):
    return sum(math.gcd(n, k) == 1 for k in range(1, n + 1))


@lru_cache(None)
def cyclotomic_ref(n):
    """Newton identities from exact Ramanujan sums, independent construction."""
    degree = totient(n)
    descending = [1]
    sums = [0] + [sum(d * mobius(n // d) for d in divisors_ref(math.gcd(n, k)))
                  for k in range(1, degree + 1)]
    for k in range(1, degree + 1):
        numerator = -sum(descending[k - j] * sums[j] for j in range(1, k + 1))
        assert numerator % k == 0
        descending.append(numerator // k)
    return tuple(reversed(descending))


def remainder_ref(coefficients, divisor):
    values = list(coefficients)
    for top in range(len(values) - 1, len(divisor) - 2, -1):
        multiple = values[top]
        for j, coefficient in enumerate(divisor):
            values[top - len(divisor) + 1 + j] -= multiple * coefficient
    return values[:len(divisor) - 1]


def shadow_ref(n, mask):
    values = [(mask >> i) & 1 for i in range(n)]
    return tuple(d for d in divisors_ref(n)[1:] if not any(remainder_ref(values, cyclotomic_ref(d))))


def polynomial_product_ref(left, right):
    return [sum(left[i] * right[k - i] for i in range(len(left)) if 0 <= k - i < len(right))
            for k in range(len(left) + len(right) - 1)]


def exact_translation_cover_ref(n, mask):
    """Enumerate possible complement sets containing zero, rather than gap DFS."""
    size = mask.bit_count()
    if not size or n % size:
        return None
    count = n // size
    full = (1 << n) - 1
    shifts = [sum(1 << ((a + t) % n) for a in range(n) if mask >> a & 1)
              for t in range(n)]
    for other in itertools.combinations(range(1, n), count - 1):
        covered = 0
        valid = True
        for t in (0,) + other:
            if covered & shifts[t]:
                valid = False
                break
            covered |= shifts[t]
        if valid and covered == full:
            return (0,) + other
    return None


def maximum_clique_size_ref(adjacency):
    """Independent subset enumeration, with no branch-and-bound recursion."""
    best = 0
    for subset in range(1, 1 << len(adjacency)):
        size = subset.bit_count()
        if size <= best:
            continue
        remaining, valid = subset, True
        while remaining:
            bit = remaining & -remaining
            vertex = bit.bit_length() - 1
            remaining ^= bit
            if remaining & ~adjacency[vertex]:
                valid = False
                break
        if valid:
            best = size
    return best


def valid_filter_certificate(n, size, orders, certificate):
    selected = set(orders)
    stage = certificate['stage']
    if stage == 'full_set':
        return size == n and selected != set(divisors_ref(n)[1:])
    if stage == 'prime_power_divisibility':
        product = 1
        for d in selected:
            prime_factors = [p for p in divisors_ref(d)[1:] if totient(p) == p - 1]
            if len(prime_factors) == 1:
                product *= prime_factors[0]
        return size % product != 0
    if stage == 'uncertainty':
        support = n - sum(totient(d) for d in selected)
        return min(size, n - size) * support < n
    if stage == 'fiber':
        p, power = certificate['prime'], certificate['missing_power']
        cofactor = n
        while cofactor % p == 0:
            cofactor //= p
        return (power not in selected
                and all(power * d in selected for d in divisors_ref(cofactor)[1:])
                and min(size, n - size) < cofactor)
    raise AssertionError('unknown necessary-filter certificate')


def audit_shadows():
    source = load_module('shadow_census')
    saved = json.loads((HERE / 'shadow_results.json').read_text())
    factor_checks = 0
    for n in range(1, 25):
        assert tuple(source.cyclotomic(n)) == cyclotomic_ref(n)
        product = [1]
        for d in divisors_ref(n):
            product = polynomial_product_ref(product, cyclotomic_ref(d))
        assert product == [-1] + [0] * (n - 1) + [1]
        factor_checks += 1
    groups, all_direct, all_certificates, numerical_diagnostics = [], 0, 0, 0
    clique_checks = closure_checks = 0
    rng = random.Random(112026)
    for census in saved['censuses']:
        n = census['N']
        lookup = {d: i for i, d in enumerate(census['orders'])}
        generated, by_subset, _ = source.enumerate_shadows(n)
        if n <= 12:
            masks = list(range(1, 1 << n))
        else:
            masks = sorted({1, (1 << n) - 1, *(1 << i for i in range(n)),
                            *(rng.randrange(1, 1 << n) for _ in range(1024))})
        reference_pairs = Counter()
        for mask in masks:
            exact = shadow_ref(n, mask)
            bits = sum(1 << lookup[d] for d in exact)
            assert by_subset[mask] == bits
            assert source.shadow(n, mask) == exact
            reference_pairs[(mask.bit_count(), bits)] += 1
            if mask in masks[:20]:
                selected = [i for i in range(n) if mask >> i & 1]
                for d in census['orders']:
                    value = sum(cmath.exp(2j * math.pi * a / d) for a in selected)
                    assert (abs(value) < 1e-8) == (d in exact)
                    numerical_diagnostics += 1
            all_direct += 1
        cells = census['cells']
        assert len(cells) == n * (1 << len(lookup)) == census['potential_pairs']
        assert len({(c['size'], c['shadow_mask']) for c in cells}) == len(cells)
        assert sum(c['realizations'] for c in cells) == (1 << n) - 1
        assert len(generated) == census['realized_pairs']
        for cell in cells:
            key = cell['size'], cell['shadow_mask']
            if n <= 12:
                assert cell['realizations'] == reference_pairs[key]
            if cell['status'] == 'realized':
                assert cell['realizations'] > 0 and cell['filter_reason'] is None
                mask = sum(1 << a for a in cell['representative_A'])
                assert mask.bit_count() == cell['size'] and shadow_ref(n, mask) == tuple(cell['orders'])
                assert source.filter_certificate(n, *key) is None
            else:
                assert cell['realizations'] == 0 and key not in generated
                if cell['status'] == 'filtered':
                    assert valid_filter_certificate(n, cell['size'], cell['orders'], cell['filter_reason'])
                    all_certificates += 1
                else:
                    assert cell['status'] == 'unrealizable'
                    assert source.filter_certificate(n, *key) is None
                    if n <= 12:
                        compatible = [(bits, count) for (size, bits), count in reference_pairs.items()
                                      if size == cell['size'] and bits & cell['shadow_mask'] == cell['shadow_mask']]
                        explanation = cell['exact_realizability_reason']
                        assert explanation['compatible_sets'] == sum(count for _, count in compatible)
                        if compatible:
                            common = (1 << len(lookup)) - 1
                            for bits, _ in compatible:
                                common &= bits
                            forced = [d for d, i in lookup.items()
                                      if common >> i & 1 and not cell['shadow_mask'] >> i & 1]
                            assert explanation['forced_orders'] == forced
                            assert explanation['kind'] == ('forced_extra_orders' if forced else 'joint_incompatibility')
                        else:
                            assert explanation['kind'] == 'no_set_vanishes_on_shadow'
                        closure_checks += 1
        assert len([c for c in cells if c['status'] == 'unrealizable']) == census['remaining_unrealizable_pairs']
        stage_total = sum(c['excluded'] for c in census['filter_stages'])
        assert stage_total + census['realized_pairs'] == census['potential_pairs']
        independent_omega = {}
        for bits in {key[1] for key in generated}:
            selected = {d for d, i in lookup.items() if bits >> i & 1}
            adjacency = [sum(1 << b for b in range(n) if a != b
                             and n // math.gcd(n, a - b) in selected) for a in range(n)]
            assert adjacency == source.shadow_graph(n, bits)
            independent_omega[bits] = maximum_clique_size_ref(adjacency)
            assert independent_omega[bits] == len(source.maximum_clique(adjacency))
            clique_checks += 1
        spectral_count = sum(row['count'] for (size, bits), row in generated.items()
                             if independent_omega[bits] == size)
        assert spectral_count == census['spectral_tiling_checks']['spectral_sets']
        groups.append(dict(N=n, direct_polynomial_subsets=len(masks),
                           exhaustive_direct_reference=n <= 12, census_subsets=(1 << n) - 1,
                           potential_pairs=len(cells), realized_pairs=len(generated),
                           filtered_certificates=sum(c['status'] == 'filtered' for c in cells),
                           necessary_filter_survivors_unrealizable=census['remaining_unrealizable_pairs']))
    # Exhaustive second tiling solver at N=8; further N=12/16 diagnostic cases.
    tiling_checks = 0
    for n in (8, 12, 16):
        masks = range(1, 1 << n) if n == 8 else [1, 3, 5, 15, (1 << n) - 1, (1 << (n // 2)) - 1, sum(1 << i for i in range(0, n, 2))]
        for mask in masks:
            reference = exact_translation_cover_ref(n, mask)
            actual = source.translation_tiling(n, mask)
            assert (reference is None) == (actual is None)
            if actual is not None:
                coverage = [sum(bool(mask >> ((x - b) % n) & 1) for b in actual) for x in range(n)]
                assert coverage == [1] * n
            tiling_checks += 1
    return dict(cyclotomic_Newton_Ramanujan_and_product_checks=factor_checks,
                direct_polynomial_subsets=all_direct,
                primitive_root_float_diagnostics=numerical_diagnostics,
                float_scope='Diagnostics only; zero decisions use exact integer remainders.',
                groups=groups, necessary_filter_certificates_checked=all_certificates,
                exhaustive_maximum_clique_shadow_graphs=clique_checks,
                independently_exhaustive_survivor_explanations=closure_checks,
                independent_translation_cover_checks=tiling_checks,
                scope='Direct exhaustive polynomial reference at N=8 and 12; seeded direct checks at N=16. The engine separately enumerates every subset of all three groups.')


def determinant(matrix):
    n = len(matrix)
    if n == 0:
        return 1
    return sum((-1)**j * matrix[0][j]
               * determinant([row[:j] + row[j + 1:] for row in matrix[1:]]) for j in range(n))


def audit_seams():
    source = json.loads((HERE / 'seam_results.json').read_text())
    matrix = source['symbolic_boundary']['row_count_matrix']
    det_checks = 0
    for x in range(-4, 5):
        shifted = [[x * int(i == j) - matrix[i][j] for j in range(4)] for i in range(4)]
        assert determinant(shifted) == (x - 1) * (x + 1) * (x*x - 4*x - 1)
        bulk = source['bulk']['matrix']
        shifted_bulk = [[x * int(i == j) - bulk[i][j] for j in range(2)] for i in range(2)]
        assert determinant(shifted_bulk) == x*x - 8*x + 1
        det_checks += 2
    rules = source['symbolic_boundary']['rules']
    words = {c: c for c in 'abcd'}
    weight = dict(zip('abcd', source['symbolic_boundary']['initial_arc_lengths']))
    word_checks = 0
    for level in range(6):
        for c in 'abcd':
            assert sum(weight[s] for s in words[c]) == source['symbolic_boundary']['checked_levels'][level]['lengths'][c]
            word_checks += 1
        words = {c: ''.join(rules[s] for s in word) for c, word in words.items()}
    collision = source['labeled_gluing']
    assert sum(collision['left_a']) == sum(collision['left_b']) == 1
    assert sorted(collision['left_a']) == sorted(collision['left_b'])
    counts = [sum(left[i] * collision['right'][i] for i in range(2))
              for left in (collision['left_a'], collision['left_b'])]
    assert counts == [1, 0]
    assert collision['Fourier_power'][0] == collision['Fourier_power'][1] == [1., 1.]
    return dict(exact_characteristic_evaluations=det_checks,
                literal_word_substitution_checks=word_checks,
                scalar_histogram_and_power_collision=True,
                full_label_gluing_counts=counts,
                geometric_scope='Exact symbolic-model algebra; no all-level geometric Spectre substitution is certified.')


def main():
    started = time.perf_counter()
    result = dict(boundary=audit_boundary(), shadows=audit_shadows(), seams=audit_seams(),
                  failures=[], interpretation='Independent finite audit. Exponential frontier width and exhaustive shadow enumeration remain; no P=NP or new all-order Fuglede/Spectre proof follows.')
    (HERE / 'audit_results.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(dict(output=str(HERE / 'audit_results.json'), failures=result['failures'],
                          elapsed_seconds=time.perf_counter() - started)))


if __name__ == '__main__':
    main()
