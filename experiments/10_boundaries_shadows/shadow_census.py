#!/usr/bin/env python3
"""Exact cyclotomic-shadow realizability in small cyclic groups.

This independently written finite control uses integer polynomial arithmetic.
It does not rerun the Fang & Fox Z_180 census or establish a new Fuglede result.
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


def trim(poly):
    result = list(poly)
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return tuple(result or [0])


def poly_divmod(numerator, denominator):
    """Integer long division by a monic polynomial; low coefficient first."""
    numerator, denominator = list(trim(numerator)), trim(denominator)
    if denominator[-1] != 1:
        raise ValueError('denominator must be monic')
    quotient = [0] * max(1, len(numerator) - len(denominator) + 1)
    while len(numerator) >= len(denominator) and any(numerator):
        coefficient = numerator[-1]
        shift = len(numerator) - len(denominator)
        quotient[shift] += coefficient
        for i, value in enumerate(denominator):
            numerator[shift + i] -= coefficient * value
        numerator = list(trim(numerator))
    return trim(quotient), trim(numerator)


def poly_multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return trim(result)


@lru_cache(None)
def cyclotomic(n):
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError('cyclotomic order must be a positive integer')
    value = (-1,) + (0,) * (n-1) + (1,)
    for d in divisors(n):
        if d == n:
            break
        value, remainder = poly_divmod(value, cyclotomic(d))
        assert remainder == (0,)
    return value


def prime_power_base(n):
    """Return p when n is a positive power of prime p, else None."""
    if n < 2:
        return None
    p = next((q for q in range(2, math.isqrt(n)+1) if n % q == 0), n)
    value = n
    while value % p == 0:
        value //= p
    return p if value == 1 else None


def _validate_group(n):
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError('group order must be an integer at least two')


def subset_mask(n, subset):
    _validate_group(n)
    if isinstance(subset, int) and not isinstance(subset, bool):
        if not 0 <= subset < 1 << n:
            raise ValueError('subset bitmask outside group')
        return subset
    mask = 0
    for a in subset:
        if isinstance(a, bool) or not isinstance(a, int) or not 0 <= a < n:
            raise ValueError('subset element outside group')
        mask |= 1 << a
    return mask


def shadow(n, subset):
    """Root orders d>1 with Phi_d dividing the subset's 0/1 mask polynomial.

    The empty set is supported by this helper (all orders vanish); the census
    itself deliberately enumerates only nonempty sets.
    """
    mask = subset_mask(n, subset)
    polynomial = tuple((mask >> a) & 1 for a in range(n))
    return tuple(d for d in divisors(n) if d > 1
                 and poly_divmod(polynomial, cyclotomic(d))[1] == (0,))


def shadow_bits(n, subset):
    orders = divisors(n)[1:]
    actual = set(shadow(n, subset))
    return sum(1 << i for i, d in enumerate(orders) if d in actual)


@lru_cache(None)
def shadow_metadata(n, bits):
    orders = divisors(n)[1:]
    selected = tuple(d for i, d in enumerate(orders) if bits >> i & 1)
    prime_product = math.prod(prime_power_base(d) or 1 for d in selected)
    support_size = n - sum(len(cyclotomic(d))-1 for d in selected)
    fiber_bounds = []
    for p in sorted({prime_power_base(d) for d in orders if prime_power_base(d)}):
        coprime = n
        while coprime % p == 0:
            coprime //= p
        power = p
        while n % power == 0:
            required = tuple(power*d for d in divisors(coprime) if d > 1)
            if power not in selected and all(d in selected for d in required):
                fiber_bounds.append(dict(prime=p, missing_power=power,
                                         required_orders=list(required), minimum_size=coprime))
            power *= p
    return dict(orders=list(selected), prime_product=prime_product,
                nonzero_fourier_frequencies=support_size, fiber_bounds=fiber_bounds)


def filter_certificate(n, size, bits):
    """First failed necessary condition, or None; passing is not realization."""
    _validate_group(n)
    if not isinstance(size, int) or not 1 <= size <= n:
        raise ValueError('nonempty subset size must lie in 1..N')
    orders = divisors(n)[1:]
    if not isinstance(bits, int) or not 0 <= bits < 1 << len(orders):
        raise ValueError('shadow bitmask outside root-order index')
    meta = shadow_metadata(n, bits)
    if size == n:
        if bits != (1 << len(orders))-1:
            return dict(stage='full_set', reason='Only the complete shadow belongs to the full group.')
        return None
    product = meta['prime_product']
    if size % product:
        return dict(stage='prime_power_divisibility', prime_product=product,
                    size=size, reason='The product of the prime-power cyclotomic values at 1 must divide size.')
    support = meta['nonzero_fourier_frequencies']
    smaller = min(size, n-size)
    if smaller * support < n:
        return dict(stage='uncertainty', size=size, complement_size=n-size,
                    fourier_support=support, required_product_at_least=n,
                    reason='Both the nonempty set and its complement obey |A|*|Fourier support| >= N.')
    for bound in meta['fiber_bounds']:
        if smaller < bound['minimum_size']:
            return dict(stage='fiber', size=size, complement_size=n-size, **bound,
                        reason='A missing prime-power coefficient forces every coprime fiber to meet the set; apply also to its complement.')
    return None


def enumerate_shadows(n):
    """Every nonempty subset, with exact Gray-code remainder updates."""
    _validate_group(n)
    orders = divisors(n)[1:]
    monomials = []
    remainders = []
    for d in orders:
        degree = len(cyclotomic(d))-1
        rows = []
        for j in range(n):
            remainder = poly_divmod((0,)*j+(1,), cyclotomic(d))[1]
            rows.append(tuple((i, value) for i, value in enumerate(remainder) if value))
        monomials.append(rows)
        remainders.append([0]*degree)
    pairs = {}
    by_subset = [0]*(1 << n)
    current_mask = size = 0
    direct_checks = 0
    for rank in range(1, 1 << n):
        moved = rank & -rank
        index = moved.bit_length()-1
        current_mask ^= moved
        sign = 1 if current_mask & moved else -1
        size += sign
        bits = 0
        for i, rows in enumerate(monomials):
            remainder = remainders[i]
            for k, coefficient in rows[index]:
                remainder[k] += sign*coefficient
            if not any(remainder):
                bits |= 1 << i
        by_subset[current_mask] = bits
        key = (size, bits)
        if key not in pairs:
            pairs[key] = dict(count=0, representative_mask=current_mask)
        pairs[key]['count'] += 1
        if rank < 65 or rank & (rank-1) == 0:
            assert shadow_bits(n, current_mask) == bits
            direct_checks += 1
    assert sum(row['count'] for row in pairs.values()) == (1 << n)-1
    return pairs, by_subset, direct_checks


def shadow_graph(n, bits):
    selected = set(shadow_metadata(n, bits)['orders'])
    adjacency = []
    for a in range(n):
        adjacency.append(sum(1 << b for b in range(n) if a != b
                             and n//math.gcd(n, (a-b) % n) in selected))
    return adjacency


def maximum_clique(adjacency):
    """Exact bitset branch-and-bound; exponential in general."""
    best = []
    def expand(candidates, chosen):
        nonlocal best
        if len(chosen)+candidates.bit_count() <= len(best):
            return
        while candidates:
            bit = candidates & -candidates
            vertex = bit.bit_length()-1
            candidates ^= bit
            next_chosen = chosen+[vertex]
            if len(next_chosen) > len(best):
                best = next_chosen
            expand(candidates & adjacency[vertex], next_chosen)
            if len(chosen)+candidates.bit_count() <= len(best):
                break
    expand((1 << len(adjacency))-1, [])
    assert all(adjacency[a] >> b & 1 for a in best for b in best if a != b)
    return best


def translation_tiling(n, subset):
    """Exact-cover DFS returning translations B, or None after exhaustive failure."""
    mask = subset_mask(n, subset)
    size = mask.bit_count()
    if size == 0:
        return None
    if n % size:
        return None
    full = (1 << n)-1
    shifts = [((mask << t) | (mask >> (n-t))) & full for t in range(n)]
    elements = [a for a in range(n) if mask >> a & 1]
    rejected = set()
    def search(covered):
        if covered == full:
            return []
        if covered in rejected:
            return None
        uncovered = full ^ covered
        first = (uncovered & -uncovered).bit_length()-1
        for a in elements:
            offset = (first-a) % n
            shifted = shifts[offset]
            if not covered & shifted:
                tail = search(covered | shifted)
                if tail is not None:
                    return [offset]+tail
        rejected.add(covered)
        return None
    tail = search(mask)  # A tiling can be translated so that B contains zero.
    result = None if tail is None else [0]+tail
    if result is not None:
        covered = 0
        for offset in result:
            assert not covered & shifts[offset]
            covered |= shifts[offset]
        assert covered == full
    return result


def run_census(n):
    _validate_group(n)
    orders = divisors(n)[1:]
    realized, by_subset, direct_checks = enumerate_shadows(n)
    cells, rejected_counts = [], Counter()
    for size in range(1, n+1):
        for bits in range(1 << len(orders)):
            key = size, bits
            certificate = filter_certificate(n, size, bits)
            if certificate:
                assert key not in realized, (n, key, certificate)
                rejected_counts[certificate['stage']] += 1
            entry = realized.get(key)
            representative = None if entry is None else [j for j in range(n) if entry['representative_mask'] >> j & 1]
            explanation = None
            if entry is None:
                supershadows = [(actual_bits, row) for (actual_size, actual_bits), row in realized.items()
                                if actual_size == size and actual_bits & bits == bits]
                compatible_sets = sum(row['count'] for _, row in supershadows)
                if not supershadows:
                    explanation = dict(kind='no_set_vanishes_on_shadow', compatible_sets=0,
                                       method='Exact exhaustive enumeration; no set of this size has even the required zeros.')
                else:
                    common = (1 << len(orders))-1
                    for actual_bits, _ in supershadows:
                        common &= actual_bits
                    forced = common & ~bits
                    explanation = dict(kind='forced_extra_orders' if forced else 'joint_incompatibility',
                        forced_orders=[d for i, d in enumerate(orders) if forced >> i & 1],
                        compatible_sets=compatible_sets,
                        method='Exact exhaustive supershadow closure; this explanation is computed after enumeration, not a cheap pre-filter.')
            cells.append(dict(size=size, shadow_mask=bits,
                              orders=shadow_metadata(n, bits)['orders'],
                              status='realized' if entry else 'filtered' if certificate else 'unrealizable',
                              filter_reason=certificate,
                              exact_realizability_reason=explanation,
                              realizations=entry['count'] if entry else 0,
                              representative_A=representative))
    remaining = n*(1 << len(orders))
    stages = []
    for name in ('full_set','prime_power_divisibility','uncertainty','fiber'):
        count = rejected_counts[name]
        remaining -= count
        stages.append(dict(stage=name, excluded=count, remaining=remaining))
    after_filters = remaining
    stages.append(dict(stage='exact_realizability', excluded=after_filters-len(realized), remaining=len(realized)))
    clique_cache = {bits:maximum_clique(shadow_graph(n,bits)) for bits in set(by_subset[1:])}
    spectral_count = tiling_count = checked = 0
    positive_example = None
    for mask in range(1, 1 << n):
        bits, size = by_subset[mask], mask.bit_count()
        clique = clique_cache[bits]
        assert len(clique) <= size
        spectral = len(clique) == size
        translations = translation_tiling(n, mask)
        tiled = translations is not None
        assert spectral == tiled, (n, mask, bits)
        spectral_count += int(spectral)
        tiling_count += int(tiled)
        checked += 1
        if spectral and positive_example is None and 1 < size < n:
            positive_example = dict(A=[i for i in range(n) if mask >> i & 1],
                                    shadow=shadow_metadata(n,bits)['orders'],
                                    spectrum=clique, translations=translations)
    false_survivors = [c for c in cells if c['status'] == 'unrealizable']
    return dict(N=n, orders=list(orders), cyclotomic_polynomials={str(d):list(cyclotomic(d)) for d in orders},
                nonempty_subsets_enumerated=(1 << n)-1,
                potential_pairs=n*(1 << len(orders)), realized_pairs=len(realized),
                necessary_filter_survivors=after_filters,
                remaining_unrealizable_pairs=len(false_survivors), filter_stages=stages,
                cells=cells, unrealizable_survivor_examples=false_survivors[:5],
                spectral_tiling_checks=dict(subsets_checked=checked,
                    spectral_sets=spectral_count, translation_tiles=tiling_count,
                    mismatches=0, positive_example=positive_example,
                    scope='Finite known small-group control, not a new Fuglede theorem. Maximum clique and exact-cover search remain exponential in general.'),
                checks=dict(Gray_vs_direct_polynomial_cases=direct_checks,
                            necessary_filter_false_negatives=0,
                            realization_multiplicities_sum=sum(v['count'] for v in realized.values())))


def main():
    for n in (8, 12, 16):
        product = (1,)
        for d in divisors(n):
            product = poly_multiply(product,cyclotomic(d))
        assert product == (-1,)+(0,)*(n-1)+(1,)
    results = dict(protocol=dict(groups=[8,12,16], arithmetic='Exact integer polynomial remainders; no floating-point zero tests',
                    nonempty_only=True, shadow='Primitive root orders d>1 dividing N for which Phi_d divides sum_(a in A) X^a',
                    enumeration='All 2^N-1 nonempty subsets by Gray code',
                    filters='Necessary conditions only, followed by exact realizability enumeration',
                    spectral_definition='An orthogonal exponential basis, not graph-Laplacian or Boolean Walsh level power',
                    inspiration='Fang & Fox cyclotomic-shadow census; independently written small controls, no upstream source code copied'),
                censuses=[run_census(n) for n in (8,12,16)],
                checks=dict(cyclotomic_product_identities=3, floating_zero_tests=0),
                interpretation=[
                    'A compressed signature is not an object: a proposed (size, shadow) pair still requires realizability.',
                    'Every rejected pair carries a necessary-condition certificate; exact finite enumeration decides survivors.',
                    'Equal shadows do not imply equal subsets, but size plus shadow determines exponential spectrality.',
                    'For the selected known small cyclic orders, independent exact tiling tests agree with spectrality.',
                    'The enumeration, maximum-clique and exact-cover routines are exponential in general.',
                    'No Z_180 census, general Fuglede resolution, P=NP claim, or polynomial search bound is provided.'])
    output = HERE/'shadow_results.json'
    output.write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps({row['N']:{'pairs':row['potential_pairs'],'realized':row['realized_pairs'],
          'after_filters':row['necessary_filter_survivors'],'false_survivors':row['remaining_unrealizable_pairs'],
          'subsets':row['nonempty_subsets_enumerated']} for row in results['censuses']}))


if __name__ == '__main__':
    main()
