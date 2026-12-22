"""Bound the exact native high line and compare two recoil interventions."""

from math import comb, sqrt

import numpy as np
from scipy.sparse.linalg import eigsh

from ..mass_blind_recoil.measure import POWERS, clock
from ..mobile_bound.sector import seam_data
from .basis import columns, decompose, operator


GUARD = 4e-12
SEED = 2026113012
PHASE_LOG = np.log(2 * 80 * 12 * 2 * len(POWERS) / 0.01)


def center_and_ceiling(defects, strength):
    return (
        (4 * defects - 2) * strength + (defects + 1) / 2,
        (4 * defects - 4) * strength + defects + 2,
    )


def verify_native(strength):
    h, _ = seam_data(strength)
    expected = np.zeros((9, 9))
    for a in range(3):
        for b in range(3):
            if a != b:
                expected[3 * a + b, 3 * a + b] = strength * (a - b)**2 + 0.5
                expected[3 * b + a, 3 * a + b] = -0.5
    np.testing.assert_allclose(h, expected, atol=2e-14)


def enclosure(matrix, center, ceiling):
    size = matrix.shape[1]
    interior = matrix[:size]
    if size == 1:
        vector = np.ones(1, dtype=complex)
    else:
        start = np.zeros(size)
        start[0] = 1
        _, vecs = eigsh(
            interior, k=1, which='LA', v0=start, tol=1e-13,
            ncv=min(12, size), maxiter=256,
        )
        vector = vecs[:, 0]
    image = matrix @ vector
    value = float(np.vdot(vector, image[:size]).real)
    residual2 = float(
        np.linalg.norm(image[:size] - value * vector)**2
        + np.linalg.norm(image[size:])**2
    )
    if ceiling is None:  # A single vacancy is exactly one state in every block.
        upper = value
        vector_error = 0.0
    else:
        gap = value + center - ceiling
        if gap <= GUARD:
            raise ArithmeticError('the Ritz value did not separate from the complement')
        upper = value + (sqrt(residual2) + GUARD)**2 / (gap - GUARD)
        vector_error = min(2., sqrt(2.) * (sqrt(residual2) + GUARD) / (gap - GUARD))
    return dict(
        offset=value,
        offset_interval=[value - GUARD, upper + GUARD],
        residual=sqrt(residual2),
        vector_error=vector_error,
    ), vector


def overlap_rate(rest, moving, action, length, errors):
    """Bounds on the accepted line per start with the ideal energy filters."""
    rest_error, moving_error = errors
    selected = abs(rest[0])
    amp = abs(np.vdot(moving, action * rest))
    err = rest_error + moving_error
    low = max(0., selected - rest_error)**2 * max(0., amp - err)**2 / length
    high = min(1., selected + rest_error)**2 * min(1., amp + err)**2 / length
    return dict(rate=selected**2 * amp**2 / length, ideal_rate_interval=[low, high])


def banks(rng, rate, source_rate, line, hit=1., momentum=1.):
    # A source line, then a target momentum and energy tag. Separate the exact
    # computed line-rate bounds from this draw from the projected outcome law.
    weights = np.array([
        1 - source_rate,
        source_rate * (1 - hit),
        source_rate * (hit - momentum),
        source_rate * momentum - rate,
        rate,
    ])
    if min(weights) < -1e-12:
        raise ArithmeticError('inconsistent projected record outcomes')
    weights = weights.clip(0)
    weight = weights / weights.sum()
    offset = line['offset']
    reading = clock(rng, offset, weight, phase_log=PHASE_LOG)
    fit = reading['fit']
    if fit is not None:
        # Full-operator uncertainty in the line phase belongs in the clock interval.
        lo, hi = line['offset_interval']
        fit['interval_with_operator_radius'] = [
            fit['offset'] - fit['radius'] + lo - offset,
            fit['offset'] + fit['radius'] + hi - offset,
        ]
    # Retain all counts when the line resolves, with compact JSON serialization.
    return dict(outcomes_before_phase=weight.tolist(), **reading)


def difference(interval, ref):
    return [interval[0] - ref[1], interval[1] - ref[0]]


def intersect(a, b):
    return bool(max(a[0], b[0]) <= min(a[1], b[1]))


def shell_interval(line, rest, center, theta):
    """Bound (E(q)^2-E(0)^2)/(4 sin(q/2)^2) at monotone corners."""
    if center + min(line[0], rest[0]) <= 0:
        raise ArithmeticError('shell comparison requires positive formation energies')
    denominator = 2 * (1 - np.cos(theta))
    return [
        float((moving - stationary) * (2 * center + moving + stationary) / denominator)
        for moving, stationary in ((line[0], rest[1]), (line[1], rest[0]))
    ]


def read_modes(n, defects, strength, center, ceiling, graph, available, modes, clocks):
    rest, v0 = enclosure(operator(graph, available, n, 0, strength, center), center, ceiling)
    source_rate = float(abs(v0[0])**2 / n)
    moment, vacancies = graph[-2:]
    rng = np.random.default_rng([SEED, n, defects, strength])
    if clocks:
        rest['clock'] = banks(rng, source_rate, source_rate, rest)
    rows = []
    for m in modes:
        theta = 2 * np.pi * m / n
        line, v = enclosure(operator(graph, available, n, m, strength, center), center, ceiling)
        errors = rest['vector_error'], line['vector_error']
        ramp = np.exp(-1j * theta * moment)
        flag = np.exp(1j * theta * np.arange(n))[vacancies].sum(axis=1) / n
        delta = difference(line['offset_interval'], rest['offset_interval'])
        rest_lower, rest_upper = (center + x for x in rest['offset_interval'])
        detectors = {
            'phase_ramp': overlap_rate(v0, v, ramp, n, errors),
            'vacancy_flag': overlap_rate(v0, v, flag, n, errors),
        }
        if clocks:
            for setting, result in detectors.items():
                flag_hit = (defects + 1) / (2 * n)
                flag_momentum = np.linalg.norm(flag * v0)**2
                detector_args = (flag_hit, flag_momentum) if setting == 'vacancy_flag' else ()
                result['clock'] = banks(rng, result['rate'], source_rate, line, *detector_args)
                fit = result['clock']['fit']
                ref = rest['clock']['fit']
                if fit is not None and ref is not None:
                    result['clock_recoil_interval'] = difference(
                        fit['interval_with_operator_radius'], ref['interval_with_operator_radius']
                    )
        rows.append(dict(
            mode=m, momentum=theta, line=line, recoil=delta,
            shell_speed_squared=shell_interval(
                line['offset_interval'], rest['offset_interval'], center, theta,
            ),
            energy_reference=[rest_lower, rest_upper],
            detectors=detectors, no_intervention_line_rate=0.,
        ))
    anchor = rows[0]
    for row in rows[1:]:
        ratio = (1 - np.cos(row['momentum'])) / (1 - np.cos(anchor['momentum']))
        prediction = [ratio * value for value in anchor['recoil']]
        row['one_cosine_forecast'] = prediction
        row['one_cosine_compatible'] = intersect(prediction, row['recoil'])
        if clocks:
            a, b = (d.get('clock_recoil_interval') for d in row['detectors'].values())
            row['both_clocks_resolved'] = bool(a and b)
            if a and b:
                row['clocks_compatible'] = intersect(a, b)
    return dict(rest=rest, momenta=rows, source_line_probability=source_rate)


def plan(lengths, dressings, strengths):
    tasks = []
    for defects in dressings:
        for length in lengths:
            for strength in strengths:
                center, ceiling = center_and_ceiling(defects, strength)
                if length >= defects + 4 and (defects == 1 or center > ceiling):
                    tasks.append((length, defects, strength))
    return tasks


def compute(n, defects, strength, capacity, max_depth, time_left, record):
    if not 5 <= n <= 63 or defects < 1 or defects % 2 != 1 or n < defects + 4:
        raise ValueError('use odd defect counts and 5–63 ports with at least four host units')
    verify_native(strength)
    center, ceiling = center_and_ceiling(defects, strength)
    if defects > 1 and center <= ceiling:
        raise ValueError('no analytic separation from the complement for this preparation')
    if defects == 1:
        ceiling = None
    universe = comb(n, defects) * comb(defects, (defects + 1)//2) // n
    masks, ends, complete = decompose(n, defects, min(capacity, universe), max_depth)
    last = len(ends) - 2
    if last < 0:
        raise ValueError('basis cap cannot fit the first complete frontier')
    checkpoints = sorted({r for r in (3, 6, 10, 15, last) if r <= last})
    modes = sorted({1, 2, n//5, n//3, n//2})
    for depth in checkpoints:
        if time_left() <= 1:
            return
        size, available = int(ends[depth]), int(ends[depth+1])
        graph = columns(masks[:available], size, n, defects)
        assert strength * graph[3][0, 0] + graph[3][0, 1] / 2 == center
        row = read_modes(n, defects, strength, center, ceiling, graph, available, modes, True)
        intervals = [row['rest']['offset_interval']] + [
            m['line']['offset_interval'] for m in row['momenta']
        ]
        tight = all(hi - lo <= 10 * GUARD for lo, hi in intervals)
        done = depth == last or tight
        record(dict(
            length=n, defects=defects, strength=strength, sharp_reference=center,
            complement_ceiling=ceiling, depth=depth, solved_orbits=size,
            checked_orbits=available, all_orbits=universe,
            complete_basis=bool(complete and size == universe),
            operator_enclosures_tight=tight, done=done,
            **row,
        ))
        if done:
            return
