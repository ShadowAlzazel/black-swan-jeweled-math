"""Exact defect coefficients and finite numerical orbit controls."""

import cmath
from itertools import product
from math import comb, sqrt

PHI = (1 + sqrt(5)) / 2


def ring_factors(preferred):
    n = len(preferred)
    if n < 3 or any(bit not in (0, 1) for bit in preferred):
        raise ValueError("a ring needs at least three binary edge preferences")
    factors = []
    for i, bit in enumerate(preferred):
        left, right, private = i + 1, (i + 1) % n + 1, n + i + 1
        signed_right = right if bit else -right
        factors.extend(((left, signed_right, private), (left, signed_right, -private)))
    return factors


def defect_coefficients(n, charge, include_lifts=False):
    lifts = 1 << (n + 1) if include_lifts else 1
    return [lifts * comb(n, k) if k % 2 == charge else 0 for k in range(n + 1)]


def violations(factors, values):
    count = 0
    for factor in factors:
        a, b, c = (values[abs(lit) - 1] ^ (lit < 0) for lit in factor)
        count += a == b == c
    return count


def ring_map(z, weights):
    """Evaluate the odd/even defect ratio, with None representing infinity."""
    if z is None:
        return None if len(weights) % 2 else 0j
    # Reflect to the left half plane so the product has modulus at most one.
    side = -1 if z.real > 0 else 1
    z *= side
    image = 1+0j
    for weight in weights:
        image *= (1 + weight*z) / (1 - weight*z)
    return None if abs(image + 1) < 1e-14 else side * (image - 1) / (image + 1)


def run_checks():
    exact_cases = []
    for n in range(3, 9):
        for charge in (0, 1):
            preferences = [i % 2 for i in range(n - 1)]
            preferences.append(charge ^ (sum(preferences) % 2))
            factors = ring_factors(preferences)
            actual = [0] * (n + 1)
            for values in product((0, 1), repeat=2*n):
                actual[violations(factors, values)] += 1
            assert actual == defect_coefficients(n, charge, include_lifts=True)
            exact_cases.append(dict(edges=n, charge=charge, assignment_counts=actual))
    for z in (-.3+.4j, .2-.2j, 1.2j, .1+.01j):
        for n in (3, 4, 9, 12):
            powers = [z**k for k in range(n + 1)]
            top = sum(a*b for a, b in zip(defect_coefficients(n, 1), powers))
            bottom = sum(a*b for a, b in zip(defect_coefficients(n, 0), powers))
            assert abs(ring_map(z, [1]*n) - top/bottom) < 1e-11
    weights = [1, PHI] * 6
    for angle in (.07, .5, 1.9, 3.0, 4.1):
        w = cmath.exp(1j * angle)
        z = (w - 1)/(w + 1)
        result = ring_map(complex(0, z.imag), weights)
        assert result is None or abs(result.real) < 1e-11
    orbits = []
    for start in (-1e-12, 1e-12):
        orbit = [complex(start)]
        for _ in range(13):
            orbit.append(ring_map(orbit[-1], [1]*12))
        assert orbit[11] is not None and abs(orbit[-1].real) >= .999999
        orbits.append([float(number.real) for number in orbit])
    return dict(exhaustive_coefficients=exact_cases,
                assignments_checked=sum(1 << (2*k) for k in range(3, 9))*2,
                ring_edges=12, initial_displacement=1e-12,
                repelling_fixed_point_multiplier=12,
                golden_boundary_derivative_lower_bound=6 + 6/PHI,
                real_orbits=orbits)
