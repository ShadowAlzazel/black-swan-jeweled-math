"""Exact cyclic counts and numerical illustrations of transfer eigenvalues."""

from fractions import Fraction
from itertools import permutations
from math import comb, cos, pi, sin, sqrt

BRANCH_POINT = 2/(3*sqrt(3))


def trace_polynomial(length):
    """Coefficients of tr(T(z)^length), with T's characteristic x³−x−z."""
    if type(length) is not int or length < 0:
        raise ValueError("length must be a nonnegative integer")
    values = [[3], [0], [2]]
    for _ in range(3, length+1):
        left, right = values[-2], [0] + values[-3]
        result = [0]*max(len(left), len(right))
        for terms in (left, right):
            for power, coefficient in enumerate(terms):
                result[power] += coefficient
        values.append(result)
    return values[length]


def coefficients_from_tiles(length):
    """Each cyclic word has one way to mark each of its tile starts."""
    if length < 1:
        raise ValueError("length must be positive")
    counts = [0]*(1 + length//3)
    for threes in range(length//3 + 1):
        remaining = length - 3*threes
        if remaining % 2:
            continue
        twos = remaining//2
        marks = twos + threes
        count = Fraction(length*comb(marks, threes), marks)
        assert count.denominator == 1
        counts[threes] = count.numerator
    return counts


def strict_cycle(length):
    """Strict CNF with a free guard per adjacent-exclusion clause."""
    if type(length) is not int or length < 3:
        raise ValueError("strict cyclic clauses require three distinct positions")
    formula = []
    for start in range(length):
        a, b, c = (1 + (start+i) % length for i in range(3))
        g = length + start + 1
        formula.extend(((a,b,c), (-a,-b,g), (-a,-b,-g)))
    return formula


def eigenvalues(z, model):
    import numpy as np

    return np.roots([1, -1, -z] if model == "fibonacci" else [1, 0, -1, -z])


def trace_zeros(length, model):
    if model == "fibonacci":
        return [complex(-1/(4*cos((2*j+1)*pi/(2*length))**2))
                for j in range(length//2)]
    markers = [(2*pi*k/length, (-1)**k)
               for k in range(length//3+1, (2*length+2)//3)]
    if length%3 == 0:
        markers = [(2*pi/3,(-1)**(length//3)), *markers, (4*pi/3, 1)]
    roots = []
    for (left,sign), (right,_) in zip(markers,markers[1:]):
        for _ in range(52):
            middle = (left+right)/2
            value = 2*cos(length*middle/2) + (-2*cos(middle/2))**length
            if value*sign > 0:
                left = middle
            else:
                right = middle
        s = cos((left+right)/4)
        roots.append(1j * 2*s/(1-4*s*s)**1.5)
    return roots


def lift_path(path, model):
    """Track a sampled path by nearest total displacement."""
    first = sorted(eigenvalues(path[0],model), key=lambda x:(x.real,x.imag))
    tracks = [first]
    for z in path[1:]:
        tracks.append(min(permutations(eigenvalues(z,model)),
                          key=lambda p: sum(abs(a-b)**2 for a,b in zip(tracks[-1],p))))
    endpoint = [min(range(len(first)), key=lambda j:abs(first[j]-x)) for x in tracks[-1]]
    max_residual = max(
        abs(x*x-x-z) if model=="fibonacci" else abs(x*x*x-x-z)
        for z,values in zip(path,tracks) for x in values)
    return tracks, endpoint, max_residual


def loop_path(model, target):
    center = -.25 if model=="fibonacci" else target*BRANCH_POINT
    radius = .43*abs(center)
    angle = pi if center>0 else 0
    rim = center + radius*complex(cos(angle),sin(angle))
    pre = [rim*k/24 for k in range(24)]
    circle = [center + radius*complex(cos(angle+2*pi*k/120),sin(angle+2*pi*k/120))
              for k in range(121)]
    return pre + circle + list(reversed(pre))


def serial(z):
    return [round(float(z.real),13),round(float(z.imag),13)]


def run():
    for length in range(1,201):
        terms = trace_polynomial(length)
        assert terms+[0]*(length//3+1-len(terms)) == coefficients_from_tiles(length)
    for length in range(3,13):
        actual = [0]*(1+length//3)
        for mask in range(1<<length):
            bits = [(mask>>i)&1 for i in range(length)]
            ring = bits + bits[:2]
            if all(not (ring[i] and ring[i+1]) and any(ring[i:i+3]) for i in range(length)):
                actual[sum(ring[i:i+3]==[1,0,0] for i in range(length))] += 1
        assert actual == coefficients_from_tiles(length)
    expected = {("fibonacci",-1): [1,0], ("plastic",-1): [0,2,1], ("plastic",1):[1,0,2]}
    views = {}
    for model in ("fibonacci","plastic"):
        views[model] = dict(loops={}, zeros={}, constants={})
        for target in ((-1,) if model=="fibonacci" else (-1,1)):
            path = loop_path(model,target)
            values, endpoint, residual = lift_path(path,model)
            assert endpoint == expected[(model,target)]
            assert residual < 1e-12
            views[model]["loops"][str(target)] = dict(path=list(map(serial,path)),
                  spectra=[[serial(z) for z in sample] for sample in values],
                  endpoint=endpoint, maximum_residual=float(residual))
        for length in (12,24,48,72):
            roots = trace_zeros(length,model)
            expected_degree = length//2 if model=="fibonacci" else max(
                i for i,a in enumerate(trace_polynomial(length)) if a)
            assert len(roots) == expected_degree
            residuals = []
            for z in roots:
                powers = [value**length for value in eigenvalues(z,model)]
                residuals.append(abs(sum(powers))/sum(map(abs,powers)))
            assert max(residuals) < 2e-6
            views[model]["zeros"][str(length)] = dict(points=list(map(serial,roots)),
                                            maximum_relative_residual=float(max(residuals)))
        samples = (1,-1) if model=="fibonacci" else (1,1j)
        views[model]["constants"] = dict((str(z),[serial(v) for v in eigenvalues(z,model)])
                                         for z in samples)
    return dict(coefficient_identities=200, cyclic_truth_tables=10,
                branch_point=BRANCH_POINT, views=views)
