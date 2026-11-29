#!/usr/bin/env python3
"""Spectral crystal assays with observed-only adaptive sampling.

This is a measurement experiment, not a physical model of fictional magic.
Only stdlib and the repository's existing NumPy dependency are used.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from statistics import mean, median

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 2026112909
RADIUS = 50.0
AMPLITUDE_RMS = 1.0
DEGREES = (2, 6, 12, 24)
BUDGETS = (12, 40, 200)
TRIALS = 8
HOLDOUT_COUNT = 4096
CANDIDATE_POOL = 1024
METHODS = ('latitude_longitude', 'fibonacci', 'random', 'adaptive_observed')
GOLDEN_FRACTION = (math.sqrt(5)-1)/2


def fibonacci_directions(n: int):
    """Equal-area z strata, golden angular increment; unit vectors."""
    index = np.arange(n, dtype=float)
    z = 1-2*(index+.5)/n
    angle = 2*math.pi*GOLDEN_FRACTION*index
    radial = np.sqrt(np.maximum(0, 1-z*z))
    return np.column_stack((radial*np.cos(angle), radial*np.sin(angle), z))


def regular_directions(n: int):
    """Exactly n equally spaced longitudes in equal-area latitude strata."""
    divisors = [k for k in range(1, n+1) if n % k == 0]
    rows = min(divisors, key=lambda k: abs(k-math.sqrt(n/2)))
    columns = n//rows
    z = np.repeat(1-2*(np.arange(rows)+.5)/rows, columns)
    angle = np.tile(2*math.pi*np.arange(columns)/columns, rows)
    radial = np.sqrt(1-z*z)
    return np.column_stack((radial*np.cos(angle), radial*np.sin(angle), z))


def random_directions(n: int, seed: int):
    rng = np.random.default_rng(seed)
    values = rng.normal(size=(n, 3))
    return values/np.linalg.norm(values, axis=1)[:, None]


def legendre(degree: int, values):
    """Evaluate P_degree by its three-term recurrence."""
    values = np.asarray(values, dtype=float)
    p0 = np.ones_like(values)
    if degree == 0:
        return p0
    p1 = values.copy()
    for ell in range(1, degree):
        p0, p1 = p1, ((2*ell+1)*values*p1-ell*p0)/(ell+1)
    return p1


def radial_field(directions, degree: int, axis, amplitude: float = AMPLITUDE_RMS):
    """A*sqrt(2l+1) P_l(u.axis); continuum uniform-sphere variance is A^2."""
    projection = np.clip(np.asarray(directions) @ np.asarray(axis), -1, 1)
    return amplitude*math.sqrt(2*degree+1)*legendre(degree, projection)


def fit_sphere(points):
    """Algebraic n-by-4 least squares, normalized for numerical conditioning.

    The radial RMS radius is recomputed from the fitted center. The intercept
    identity agrees up to roundoff. Rank deficiency is explicitly reported.
    """
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or len(points) < 4:
        raise ValueError('At least four three-dimensional points are required')
    scale = float(np.sqrt(np.mean(np.sum(points*points, axis=1))))
    if not scale > 0:
        raise ValueError('Nonzero point scale is required')
    normalized = points/scale
    design = np.column_stack((2*normalized, np.ones(len(points))))
    solution, _, rank, singular = np.linalg.lstsq(design, np.sum(normalized**2, axis=1), rcond=None)
    center = scale*solution[:3]
    radii = np.linalg.norm(points-center, axis=1)
    radius = float(np.sqrt(np.mean(radii*radii)))
    residuals = radii-radius
    implicit_radius_squared = scale*scale*(solution[3]+np.dot(solution[:3], solution[:3]))
    identity = 2*radius*np.mean(residuals)+np.mean(residuals**2)
    assert abs(identity) < 1e-9
    assert np.mean(residuals) <= 1e-10
    assert abs(implicit_radius_squared-radius**2) < 1e-8
    return {
        'status': 'ok' if rank == 4 else 'rank_deficient',
        'center': center, 'radius': radius, 'residuals': residuals,
        'rank': int(rank),
        'condition_number': float(singular[0]/singular[-1]) if rank == 4 else None,
        'rms_residual_identity_error': float(abs(identity)),
        'mean_residual': float(np.mean(residuals)),
    }


def adaptive_directions(n: int, observed_field, seed: int, pool_size: int = CANDIDATE_POOL):
    """Choose directions using coverage and already observed scalar values.

    The callback is called only at a selected direction. Candidate field values
    are never read during selection. The nonuniform sample is not an unbiased
    variance estimator. Candidate scores are coverage * bounded observed weight.
    """
    if not 4 <= n <= pool_size+4:
        raise ValueError('adaptive count must be between 4 and pool_size+4')
    candidates = random_directions(pool_size, seed)
    tetra = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]], dtype=float)/math.sqrt(3)
    chosen = [row.copy() for row in tetra]
    observed = [float(observed_field(row)) for row in chosen]
    distances = 2-2*(candidates @ tetra.T)
    nearest = np.argmin(distances, axis=1)
    minimum = np.min(distances, axis=1)
    available = np.ones(pool_size, dtype=bool)
    while len(chosen) < n:
        values = np.asarray(observed)
        contrast = np.abs(values[nearest]-np.mean(values))/(np.std(values)+.25)
        weight = 1+2*np.clip(contrast, 0, 2)
        scores = minimum*weight
        scores[~available] = -1
        index = int(np.argmax(scores))
        point = candidates[index].copy()
        available[index] = False
        chosen.append(point)
        observed.append(float(observed_field(point)))
        if len(chosen) < n:
            distance = 2-2*(candidates @ point)
            closer = distance < minimum
            minimum[closer] = distance[closer]
            nearest[closer] = len(chosen)-1
    return np.asarray(chosen), np.asarray(observed)


def ring_statistics(values):
    values = np.asarray(values, dtype=float)
    size = len(values)
    coefficients = np.fft.fft(values)/size
    eigenvalues = 4*np.sin(math.pi*np.arange(size)/size)**2
    energy = float(np.sum((values-np.roll(values, 1))**2))
    spectral_energy = float(size*np.sum(eigenvalues*np.abs(coefficients)**2))
    parseval_error = abs(float(np.mean(values**2))-float(np.sum(np.abs(coefficients)**2)))
    assert abs(energy-spectral_energy) < 1e-9
    assert parseval_error < 1e-12
    return dict(values=values.tolist(), mean=float(np.mean(values)),
                sample_sd=float(np.std(values, ddof=1)),
                population_variance=float(np.var(values)),
                dirichlet_energy=energy, spectral_dirichlet_energy=spectral_energy,
                parseval_error=parseval_error,
                fourier_power=(np.abs(coefficients)**2).tolist(),
                laplacian_eigenvalues=eigenvalues.tolist())


def ring_experiment():
    base = np.r_[np.ones(32), -np.ones(32)]
    shuffle = np.random.default_rng(SEED).permutation(base)
    patterns = {'clustered': base, 'alternating': np.tile([1.,-1.], 32), 'shuffled': shuffle}
    result = {name:ring_statistics(values) for name, values in patterns.items()}
    assert all(np.array_equal(np.sort(base), np.sort(values)) for values in patterns.values())
    twelve = {name:ring_statistics(values) for name, values in
              {'clustered':[1.]*6+[-1.]*6, 'alternating':[1.,-1.]*6}.items()}
    assert twelve['clustered']['dirichlet_energy'] == 8
    assert twelve['alternating']['dirichlet_energy'] == 48
    return {'status':'observed', 'same_multiset':True, 'patterns_64':result, 'worked_example_12':twelve,
            'identity':'J(delta)=sum_edges(delta_i-delta_j)^2 = n*sum_k 4sin^2(pi*k/n)|FFT(delta)_k/n|^2'}


def aliasing_experiment():
    size, frequency, amplitude = 12, 12, 3.
    angles = {
        'regular':2*math.pi*np.arange(size)/size,
        'golden':2*math.pi*((GOLDEN_FRACTION*np.arange(size)) % 1),
        'random':np.random.default_rng(SEED+41).uniform(0, 2*math.pi, size),
    }
    rows = {}
    for name, theta in angles.items():
        values = amplitude*np.sin(frequency*theta)
        rows[name] = dict(angles=theta.tolist(), samples=values.tolist(),
                          sample_sd=float(np.std(values, ddof=1)),
                          population_rms=float(np.sqrt(np.mean(values**2))),
                          largest_sampled_absolute_height=float(np.max(np.abs(values))))
    assert rows['regular']['largest_sampled_absolute_height'] < 1e-12
    return dict(status='observed', field='h(theta)=3*sin(12*theta)',
                analytic_peak_absolute_height=3., analytic_population_sd=3/math.sqrt(2),
                regular_samples_mathematically_all_zero=True, samplers=rows,
                scope='A deliberately aligned circular cross-section. This is not a guarantee for random or golden sampling on arbitrary surfaces.')


def quartile_fences(values, method):
    values = sorted(values)
    half = len(values)//2
    low, high = values[:half], values[-half:]
    reducer = mean if method == 'half_means' else median
    q1, q3 = reducer(low), reducer(high)
    iqr = q3-q1
    return dict(q1=q1, q3=q3, iqr=iqr, lower=q1-1.5*iqr, upper=q3+1.5*iqr)


def calibration_experiment():
    calibration = [-.7, 0., 1.7, 3., 7., 6., 5.5, 3., 1., 0., -1., -2.]
    heldout = 14.
    cases = {}
    for name, observations in [('original',calibration),('one_deep_pit',calibration+[-20.])]:
        cases[name] = {}
        for method in ('half_means','median_halves'):
            fences = quartile_fences(observations,method)
            fences['heldout_14_flagged'] = not fences['lower'] <= heldout <= fences['upper']
            cases[name][method] = fences
    assert cases['original']['half_means']['heldout_14_flagged']
    assert not cases['one_deep_pit']['half_means']['heldout_14_flagged']
    assert cases['one_deep_pit']['median_halves']['heldout_14_flagged']
    return dict(status='observed', calibration_values=calibration, heldout_test_value=heldout,
                heldout_value_included_in_calibration=False, results=cases,
                scope='A scalar calibration fixture from the worldbuilding reference. These numbers are not claimed to be residuals of its incompatible RMS sphere fit. For odd sizes, the middle observation is excluded from both halves.')


def corrections_experiment():
    values = np.array([-.7,0,1.7,3,7,6,5.5,3,1,0,-1,-2])
    implied_radius = -np.mean(values**2)/(2*np.mean(values))
    points = RADIUS*fibonacci_directions(200)
    baseline = fit_sphere(points)
    translated = fit_sphere(points+np.array([300.,-25.,12.]))
    assert abs(baseline['radius']-translated['radius']) < 1e-9
    assert np.max(np.abs(translated['residuals'])) < 1e-9
    planar = fit_sphere(np.array([[1.,0.,0.],[0.,1.,0.],[-1.,0.,0.],[0.,-1.,0.]]))
    assert planar['status'] == 'rank_deficient'
    return dict(status='observed',
                rms_identity='2*R*mean(delta)+mean(delta^2)=0, so mean(delta)<=0 for positive R',
                supplied_fixture_mean=float(np.mean(values)),
                incompatible_implied_radius=float(implied_radius),
                rigid_translation=dict(offset=[300,-25,12], radius_before=baseline['radius'],
                                       radius_after=translated['radius'],
                                       max_absolute_residual_after=float(np.max(np.abs(translated['residuals'])))),
                four_coplanar_points=dict(rank=planar['rank'],status=planar['status']),
                interpretation='Rigid stale position is not shape deformation. Four points need affine independence to determine a unique sphere.')


def sphere_experiment():
    holdout = fibonacci_directions(HOLDOUT_COUNT)
    rows, example, examples = [], None, []
    maximum_identity_error = 0.
    for degree in DEGREES:
        for trial in range(TRIALS):
            seed = SEED+10000*degree+100*trial
            axis = random_directions(1, seed)[0]
            if trial == 0:
                examples.append(dict(degree=degree,trial=trial,axis=axis.tolist(),
                                     radius=RADIUS,amplitude_rms=AMPLITUDE_RMS,cases=[]))
            callback_calls = [0]
            def observe(direction):
                callback_calls[0] += 1
                return radial_field(np.asarray(direction)[None,:], degree, axis)[0]
            adaptive, adaptive_observations = adaptive_directions(max(BUDGETS), observe, seed+7)
            assert callback_calls[0] == max(BUDGETS)
            random_points = random_directions(max(BUDGETS), seed+11)
            holdout_field = radial_field(holdout, degree, axis)
            holdout_points = holdout*(RADIUS+holdout_field)[:,None]
            assert np.min(RADIUS+holdout_field) > 0
            for budget in BUDGETS:
                samples = {'latitude_longitude':regular_directions(budget),
                           'fibonacci':fibonacci_directions(budget),
                           'random':random_points[:budget],
                           'adaptive_observed':adaptive[:budget]}
                for method, directions in samples.items():
                    field = (adaptive_observations[:budget] if method == 'adaptive_observed'
                             else radial_field(directions,degree,axis))
                    points = directions*(RADIUS+field)[:,None]
                    fitted = fit_sphere(points)
                    assert fitted['rank'] == 4
                    center = fitted['center']
                    heldout_residuals = np.linalg.norm(holdout_points-center,axis=1)-fitted['radius']
                    sd = float(np.std(fitted['residuals'],ddof=1))
                    holdout_sd = float(np.std(heldout_residuals))
                    radial_sd = float(np.std(field,ddof=1))
                    row = dict(degree=degree, trial=trial, seed=seed, axis=axis.tolist(),
                               samples=budget, method=method,
                               measurement_evaluations=budget,
                               adaptive_candidate_distance_evaluations=(budget-1)*CANDIDATE_POOL if method=='adaptive_observed' else 0,
                               adaptive_candidate_score_evaluations=(budget-4)*CANDIDATE_POOL if method=='adaptive_observed' else 0,
                               analytic_radial_population_sd=AMPLITUDE_RMS,
                               measured_radial_sample_sd=radial_sd,
                               radial_sd_absolute_error=abs(radial_sd-AMPLITUDE_RMS),
                               fitted_radius=fitted['radius'],
                               radius_absolute_error=abs(fitted['radius']-math.sqrt(RADIUS**2+AMPLITUDE_RMS**2)),
                               center_error=float(np.linalg.norm(center)),
                               fitted_residual_sample_sd=sd,
                               heldout_residual_population_sd=holdout_sd,
                               absolute_in_sample_vs_holdout_sd_gap=abs(sd-holdout_sd),
                               heldout_residual_rms=float(np.sqrt(np.mean(heldout_residuals**2))),
                               condition_number=fitted['condition_number'],
                               residual_mean=fitted['mean_residual'],
                               rms_identity_error=fitted['rms_residual_identity_error'])
                    rows.append(row)
                    maximum_identity_error = max(maximum_identity_error,row['rms_identity_error'])
                    if trial == 0:
                        examples[-1]['cases'].append(dict(
                            method=method,n=budget,sample_points=points.tolist(),
                            fitted_center=center.tolist(),fitted_radius=fitted['radius'],
                            sample_sd=sd,holdout_sd=holdout_sd,raw_sigma=radial_sd,
                            condition_number=fitted['condition_number'],
                            measurements=budget))
                    if degree == 12 and trial == 0 and budget == 40 and method == 'fibonacci':
                        example = dict(degree=degree, axis=axis.tolist(), radius=RADIUS,
                                       amplitude_rms=AMPLITUDE_RMS, directions=directions.tolist(),
                                       points=points.tolist(), observed_field=field.tolist(),
                                       fitted_center=center.tolist(), fitted_radius=fitted['radius'],
                                       fitted_residuals=fitted['residuals'].tolist(),
                                       metrics=row,
                                       dense_directions=holdout[::8].tolist(),
                                       dense_field=holdout_field[::8].tolist())
    summary=[]
    for degree in DEGREES:
        for budget in BUDGETS:
            for method in METHODS:
                selected=[row for row in rows if row['degree']==degree and row['samples']==budget and row['method']==method]
                assert len(selected)==TRIALS
                summary.append(dict(degree=degree,samples=budget,method=method,trials=TRIALS,
                    mean_radial_sd_absolute_error=float(np.mean([r['radial_sd_absolute_error'] for r in selected])),
                    mean_center_error=float(np.mean([r['center_error'] for r in selected])),
                    mean_radius_absolute_error=float(np.mean([r['radius_absolute_error'] for r in selected])),
                    mean_in_sample_residual_sd=float(np.mean([r['fitted_residual_sample_sd'] for r in selected])),
                    mean_heldout_residual_sd=float(np.mean([r['heldout_residual_population_sd'] for r in selected])),
                    mean_absolute_in_sample_vs_holdout_sd_gap=float(np.mean([r['absolute_in_sample_vs_holdout_sd_gap'] for r in selected])),
                    mean_heldout_residual_rms=float(np.mean([r['heldout_residual_rms'] for r in selected]))))
    return rows,summary,example,examples,maximum_identity_error


def continuum_sphere_reference(degree: int, axis):
    """Axisymmetric algebraic-sphere reference from polynomial moments.

    Gauss-Legendre order 64 integrates the needed polynomials (degree at most
    3*l+1 here) exactly in exact arithmetic. NumPy evaluation has roundoff;
    this is a numerical reference, not an interval-certified computation.
    For odd modes, the reference center is not assumed to be the origin.
    """
    nodes, weights = np.polynomial.legendre.leggauss(64)
    radius = RADIUS+AMPLITUDE_RMS*math.sqrt(2*degree+1)*legendre(degree,nodes)
    average = lambda values: float(np.dot(weights,values)/2)
    mean_point_axial = average(radius*nodes)
    mean_radius_squared = average(radius**2)
    point_second_axial = average(radius**2*nodes**2)
    point_radius_squared_axial = average(radius**3*nodes)
    covariance_axial = point_second_axial-mean_point_axial**2
    center_axial = (point_radius_squared_axial-mean_point_axial*mean_radius_squared)/(2*covariance_axial)
    fitted_radius = math.sqrt(mean_radius_squared-2*center_axial*mean_point_axial+center_axial**2)
    center = center_axial*np.asarray(axis)
    return dict(center=center,radius=fitted_radius,center_axial=center_axial,
                quadrature_order=64,polynomial_degree_required=3*degree+1,
                scope='Continuum polynomial moment equations evaluated in floating point; no zero-center assumption for odd degrees')


def odd_control_experiment():
    """Separate symmetry controls; does not change the primary 384 assays."""
    holdout = fibonacci_directions(HOLDOUT_COUNT)
    rows=[]
    largest_identity_error=0.
    for degree in (3,13):
        for trial in range(4):
            seed=SEED+700000+10000*degree+100*trial
            axis=random_directions(1,seed)[0]
            reference=continuum_sphere_reference(degree,axis)
            calls=[0]
            def observe(direction):
                calls[0]+=1
                return radial_field(np.asarray(direction)[None,:],degree,axis)[0]
            adaptive, adaptive_observed=adaptive_directions(max(BUDGETS),observe,seed+7)
            assert calls[0]==max(BUDGETS)
            randomized=random_directions(max(BUDGETS),seed+11)
            validation_field=radial_field(holdout,degree,axis)
            validation_points=holdout*(RADIUS+validation_field)[:,None]
            assert np.min(RADIUS+validation_field)>0
            for budget in BUDGETS:
                sets={'latitude_longitude':regular_directions(budget),
                      'fibonacci':fibonacci_directions(budget),
                      'random':randomized[:budget],
                      'adaptive_observed':adaptive[:budget]}
                for method,directions in sets.items():
                    field=(adaptive_observed[:budget] if method=='adaptive_observed'
                           else radial_field(directions,degree,axis))
                    points=directions*(RADIUS+field)[:,None]
                    fitted=fit_sphere(points)
                    assert fitted['rank']==4
                    heldout=np.linalg.norm(validation_points-fitted['center'],axis=1)-fitted['radius']
                    sample_sd=float(np.std(fitted['residuals'],ddof=1))
                    heldout_sd=float(np.std(heldout))
                    radial_sd=float(np.std(field,ddof=1))
                    rows.append(dict(degree=degree,trial=trial,seed=seed,axis=axis.tolist(),
                        samples=budget,method=method,measurement_evaluations=budget,
                        adaptive_candidate_distance_evaluations=(budget-1)*CANDIDATE_POOL if method=='adaptive_observed' else 0,
                        adaptive_candidate_score_evaluations=(budget-4)*CANDIDATE_POOL if method=='adaptive_observed' else 0,
                        analytic_radial_population_sd=AMPLITUDE_RMS,
                        measured_radial_sample_sd=radial_sd,radial_sd_absolute_error=abs(radial_sd-AMPLITUDE_RMS),
                        fitted_radius=fitted['radius'],radius_absolute_error=abs(fitted['radius']-reference['radius']),
                        fitted_center=fitted['center'].tolist(),
                        center_error=float(np.linalg.norm(fitted['center']-reference['center'])),
                        reference_center=reference['center'].tolist(),reference_radius=reference['radius'],
                        reference_center_axial=reference['center_axial'],
                        reference_method=reference['scope'],reference_quadrature_order=64,
                        fitted_residual_sample_sd=sample_sd,
                        heldout_residual_population_sd=heldout_sd,
                        absolute_in_sample_vs_holdout_sd_gap=abs(sample_sd-heldout_sd),
                        heldout_residual_rms=float(np.sqrt(np.mean(heldout**2))),
                        condition_number=fitted['condition_number'],residual_mean=fitted['mean_residual'],
                        rms_identity_error=fitted['rms_residual_identity_error']))
                    largest_identity_error=max(largest_identity_error,fitted['rms_residual_identity_error'])
    summary=[]
    for degree in (3,13):
        for budget in BUDGETS:
            for method in METHODS:
                selected=[row for row in rows if row['degree']==degree and row['samples']==budget and row['method']==method]
                assert len(selected)==4
                summary.append(dict(degree=degree,samples=budget,method=method,trials=4,
                    mean_radial_sd_absolute_error=float(np.mean([r['radial_sd_absolute_error'] for r in selected])),
                    mean_center_error=float(np.mean([r['center_error'] for r in selected])),
                    mean_radius_absolute_error=float(np.mean([r['radius_absolute_error'] for r in selected])),
                    mean_in_sample_residual_sd=float(np.mean([r['fitted_residual_sample_sd'] for r in selected])),
                    mean_heldout_residual_sd=float(np.mean([r['heldout_residual_population_sd'] for r in selected])),
                    mean_absolute_in_sample_vs_holdout_sd_gap=float(np.mean([r['absolute_in_sample_vs_holdout_sd_gap'] for r in selected])),
                    mean_heldout_residual_rms=float(np.mean([r['heldout_residual_rms'] for r in selected]))))
    assert len(rows)==96
    checks=dict(assays=len(rows),degrees=[3,13],trials_per_degree=4,measurement_noise_mm=0,
                all_full_rank=True,maximum_rms_residual_identity_error=largest_identity_error,
                reference='Continuum algebraic-sphere polynomial moments by order-64 Gauss-Legendre quadrature; center is not assumed zero',
                scope='Separate finite odd-degree control for the antipodal-symmetry advantage; no universal sampler ranking')
    return rows,summary,checks


def run_experiment():
    runs,summary,example,examples,identity_error=sphere_experiment()
    odd_runs,odd_summary,odd_checks=odd_control_experiment()
    return dict(
        protocol=dict(seed=SEED, nominal_radius_mm=RADIUS,amplitude_population_rms_mm=AMPLITUDE_RMS,
                      degrees=list(DEGREES),sample_budgets=list(BUDGETS),trials_per_degree=TRIALS,
                      samplers=list(METHODS),sphere_assays=len(runs),odd_control_assays=len(odd_runs),measurement_noise_mm=0,
                      holdout_directions=HOLDOUT_COUNT,holdout_kind='Separate deterministic Fibonacci grid, never used for sample selection',
                      fitting='Normalized algebraic n-by-4 least squares via numpy.linalg.lstsq; radial RMS radius',
                      field='delta(u)=A*sqrt(2*l+1)*P_l(dot(u,axis))',
                      analytic_field_statistics='Continuum uniform-sphere mean 0 and variance A^2; all l are positive even degrees',
                      analytic_algebraic_sphere='By antipodal symmetry center=0; radius=sqrt(R0^2+A^2). These are continuum reference values, not a finite held-out fit.',
                      symmetry_control='All chosen degrees are even. The regular grids have exact antipodal pairs and therefore fit center=0 by construction; other methods are not paired. This favorable model/sampler match must not be interpreted as a universal ranking.',
                      adaptive_candidate_pool=CANDIDATE_POOL,
                      adaptive_selection='Coverage times a bounded weight from already observed radial values; no unmeasured field is consulted',
                      adaptive_prefixes='Generate the first 200 causally and reuse prefixes of 12 and 40; prefix decisions do not use later observations',
                      cost_scope='Measurement counts match. Candidate distance and score evaluations are additional explicitly counted operations; these counts omit other setup, fitting and validation costs.',
                      heldout_scope='Finite numerical held-out diagnostics, not rigorous whole-surface certificates',
                      sample_sd_convention='ddof=1 for assay samples; ddof=0 for separate held-out grid'),
        ring=ring_experiment(),aliasing=aliasing_experiment(),sphere_summary=summary,
        sphere_runs=runs,sphere_example=example,sphere_examples=examples,corrections=corrections_experiment(),
        odd_control_runs=odd_runs,odd_control_summary=odd_summary,odd_control_checks=odd_checks,
        calibration=calibration_experiment(),
        checks=dict(sphere_assays=len(runs),all_full_rank=True,maximum_rms_residual_identity_error=identity_error,
                    finite_results=True,adaptive_observer_only=True),
        interpretation=[
            'Matching variance does not match spatial structure or Dirichlet energy.',
            'A fixed finite sampling pattern can be blind to an aligned corrugation.',
            'Random axes are paired across samplers; this finite generated family is not all surfaces.',
            'Regular-grid center errors vanish because the generated even-degree surfaces and grids share antipodal symmetry. This is a structural control, not a general guarantee for asymmetric surfaces.',
            'Adaptive sampling may emphasize extrema and bias raw variance. Its measured-sample sigma is judged against a separate untouched hold-out set.',
            'No sampling method certifies arbitrary unseen geometry without assumptions on regularity or bandwidth.',
            'The proposed fictional crystal laws are not assumed to be physical laws.',
            'This experiment proposes no general SAT speedup or P=NP conclusion.'])


def main():
    result=run_experiment()
    output=HERE/'crystal_results.json'
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(output=str(output),checks=result['checks'],
                         ring_energies={k:v['dirichlet_energy'] for k,v in result['ring']['patterns_64'].items()})))


if __name__=='__main__':
    main()
