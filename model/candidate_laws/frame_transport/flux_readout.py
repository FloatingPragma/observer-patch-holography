"""Reconstruct the effective face source from a framed load's sharp port readings.

The local observer prepares each of its twelve ports and retains the complete
arrival table at the three registered exposures. The inverse receives those
tables in its own port chart, the charge, the total twelve and the specified
face-sum branch. The generator is used by the forward experiment only.
"""
from fractions import Fraction
from functools import lru_cache
from math import ceil, factorial, isqrt

from mpmath import iv
import numpy as np
import sympy as sp
from scipy.optimize import brentq

from model.evaluation.patch_spatial_readout import transitions
from . import flux_closure, flux_completion, law


EXPOSURES = (1 / 8, 2 / 8, 3 / 8)
WEIGHTS = (Fraction(3, 2), Fraction(-3, 5), Fraction(1, 10))
FACE_BRANCH = (1.5, 4.5)


def _close(actual, expected, message, tolerance=1e-10):
    if not np.allclose(actual, expected, rtol=0, atol=tolerance):
        raise ArithmeticError(message)


@lru_cache(maxsize=1)
def _geometry():
    curl, faces = flux_completion.face_incidence()
    # The dual graph is connected. These maps return the mean-zero face sines
    # from their oriented differences, and the source from its face sums.
    n = curl.rows
    integrate = (curl * curl.T + sp.ones(n)).inv() * curl
    invert = (faces.T * faces).inv() * faces.T
    if integrate * curl.T != sp.eye(n) - sp.ones(n) / n or invert * faces != sp.eye(law.PORTS):
        raise ArithmeticError('the observer chart does not support face reconstruction')
    return tuple(np.asarray(m, float) for m in (curl, faces, integrate, invert))


def port_tables(generator):
    """All detector probabilities, with rows for final and columns for prepared ports."""
    return np.array([transitions(generator, t) for t in EXPOSURES])


def reciprocal_coefficients(tables):
    """Estimate the cubic term of each directed probability difference from port records."""
    tables = np.asarray(tables)
    if (tables.shape != (3, law.PORTS, law.PORTS) or not np.isrealobj(tables)
            or not np.all(np.isfinite(tables)) or np.any(tables < 0)
            or not np.allclose(tables.sum(axis=1), 1, atol=1e-10, rtol=0)):
        raise ValueError('expected three complete sharp-port arrival tables')
    a, b = np.asarray(law.CELL_SEAMS).T
    return sum(float(w) * (table[b, a] - table[a, b]) / t**3
               for w, t, table in zip(WEIGHTS, EXPOSURES, tables, strict=True))


@lru_cache(maxsize=1)
def cubic_error_bound():
    """Uniform truncation bound on an edge, at the three exact exposure ratios.

    After subtracting a scalar the generator has zero diagonal and hopping
    magnitude 1/2. Absolute walk counts majorize each power. The remaining
    odd Taylor tail uses spectral diameter at most five and total absolute
    spectral coefficient at most two for the reciprocal difference.
    """
    a, b = np.asarray(law.CELL_SEAMS).T
    graph = np.zeros((law.PORTS, law.PORTS), dtype=np.int64)
    graph[a, b] = graph[b, a] = 1
    walks = [int(np.linalg.matrix_power(graph, k)[b, a].max()) for k in range(16)]
    h = Fraction(1, 8)
    error = Fraction(0)
    for k in (9, 11, 13, 15):
        majorant = sum(Fraction(walks[j] * walks[k-j], factorial(j) * factorial(k-j))
                       for j in range(k + 1)) * Fraction(2, 2**k)
        weight = sum(w * n**(k - 3) for n, w in enumerate(WEIGHTS, 1))
        error += abs(weight) * h**(k - 3) * majorant
    for n, w in enumerate(WEIGHTS, 1):
        t = n * h
        error += abs(w) * 2 * (5*t)**17 / (factorial(17) * t**3)
    return error


def _scale(species):
    if species not in law.FRAMED:
        raise ValueError('the inverse requires one of the two framed loads')
    return 2 * np.pi * abs(species.load) / 60


def recover_source(species, cubic, coefficient_error=0):
    """Invert exact cubic coefficients or their three-exposure estimates on FACE_BRANCH."""
    cubic = np.asarray(cubic)
    if cubic.shape != (len(law.CELL_SEAMS),) or not np.isrealobj(cubic) or not np.isfinite(cubic).all():
        raise ValueError('one real reciprocal coefficient per seam is required')
    if not np.isfinite(coefficient_error) or coefficient_error < 0:
        raise ValueError('expected a finite nonnegative cubic coefficient error')
    curl, faces, integrate, invert = _geometry()
    residual = np.eye(curl.shape[1]) - curl.T @ integrate
    if max(abs(residual @ cubic)) > np.linalg.norm(residual, np.inf) * coefficient_error + 1e-10:
        raise ValueError('the coefficients do not integrate to face sine differences')
    centered = 4 * (integrate @ cubic)
    alpha = _scale(species)
    min_sine, max_sine = np.sin(alpha * np.array(FACE_BRANCH))
    center_error = 4 * np.linalg.norm(integrate, np.inf) * coefficient_error
    low = min_sine - min(centered) - 2 * center_error
    high = max_sine - max(centered) + 2 * center_error

    def face_values(offset):
        return np.arcsin(np.clip(centered + offset, min_sine, max_sine)) / alpha

    def excess(offset):
        return face_values(offset).sum() - 60

    # For a compatible truth its offset plus/minus center_error brackets
    # the winding root even on the two closed endpoints. Clipping to the
    # declared branch is monotone and cannot increase the per-face error.
    if low - high > 1e-12 or excess(low) > 1e-10 or excess(high) < -1e-10:
        raise ValueError('the records are incompatible with this inverse branch')
    if low >= high:
        offset = (low + high) / 2
    elif excess(low) >= 0:
        offset = low
    elif excess(high) <= 0:
        offset = high
    else:
        offset = brentq(excess, low, high, xtol=1e-15)
    values = face_values(offset)
    source = invert @ values
    residual = np.eye(faces.shape[0]) - faces @ invert
    sine_error = 2 * center_error
    face_error = sine_error / (alpha * np.cos(alpha * FACE_BRANCH[1]))
    if max(abs(values - faces @ source)) > np.linalg.norm(residual, np.inf) * face_error + 1e-10:
        raise ValueError('the faces cannot be supplied by a port source on this branch')
    return source


def _coefficient_error(probability_error):
    if not np.isfinite(probability_error) or probability_error < 0:
        raise ValueError('expected a finite nonnegative probability error')
    return float(cubic_error_bound()) + 2 * probability_error * sum(
        abs(float(w)) / t**3 for t, w in zip(EXPOSURES, WEIGHTS, strict=True))


def source_error_bound(species, probability_error=0):
    """Uniform port-source error for a compatible truth when the branch inverse exists."""
    _, _, integrate, invert = _geometry()
    # The scalar fixed by the sum-of-faces constraint shifts by at most the
    # largest centering error, by monotonicity on the selected branch.
    alpha = _scale(species)
    return (8 * np.linalg.norm(integrate, np.inf) * np.linalg.norm(invert, np.inf) * _coefficient_error(probability_error)
            / (alpha * np.cos(alpha * FACE_BRANCH[1])))


def source_from_tables(species, tables, probability_error=0):
    """Invert the reciprocal signal, then check every reported arrival against its allowed forward error."""
    bound = source_error_bound(species, probability_error)
    source = recover_source(species, reciprocal_coefficients(tables), _coefficient_error(probability_error))
    predictions = port_tables(law.framed_cell_cost(species, source))
    # For equal totals the constant-chart term cancels. Each edge has
    # |delta H| <= alpha/2 times its kernel row norm times the source error.
    # Duhamel gives |delta P| <= 2t ||delta H|| for every pair of ports.
    row_sums = np.zeros(law.PORTS)
    for (a, b), row in zip(law.CELL_SEAMS, law._load_kernel(), strict=True):
        row_sums[[a, b]] += sum(abs(row))
    for t, observed, predicted in zip(EXPOSURES, tables, predictions, strict=True):
        allowed = probability_error + t * _scale(species) * max(row_sums) * bound
        if np.max(abs(observed - predicted)) > allowed + 1e-12:
            raise ValueError('the full arrival probabilities exceed their forward consistency bound')
    return source


_AMPLITUDE_SCALE = 2**30
_TAYLOR_DEGREE = 10


@lru_cache(maxsize=16)
def _amplitude_enclosure(species, twelfths):
    """Integer centers and a common radius for |U_ba| at the three declared exposures."""
    scale, degree = _AMPLITUDE_SCALE, _TAYLOR_DEGREE
    period, link_map = flux_completion._chart_map()
    if len(twelfths) != law.PORTS or any(type(x) is not int for x in twelfths) or sum(twelfths) != 144:
        raise ValueError('expected a total-twelve source in exact twelfths')
    re = np.zeros((law.PORTS, law.PORTS), dtype=object)
    im = re.copy()
    for (a, b), num in zip(law.CELL_SEAMS, link_map @ np.asarray(twelfths, dtype=object), strict=True):
        den = period * 12
        angle = 2 * iv.pi * (int(num) * species.load % den) / den
        sign = -1 if species.load * int(law.UNIT_LINKS[a, b]) % 2 else 1
        # Off-diagonal entry of -i H. Its transposed entry is minus its conjugate.
        for component, table, mirror in ((-sign * iv.sin(angle)/2, re, -1), (sign * iv.cos(angle)/2, im, 1)):
            integer = round(float(component.mid) * scale)
            if not (abs(component * scale - integer) <= 1):
                raise ArithmeticError('the exact phase lies outside its rounding interval')
            table[b, a], table[a, b] = integer, mirror * integer

    identity = np.eye(law.PORTS, dtype=int).astype(object)
    powers = [(identity, 0 * identity)]
    for _ in range(degree):
        x, y = powers[-1]
        powers.append((x @ re - y @ im, y @ re + x @ im))
    denom = factorial(degree) * (8 * scale)**degree
    centers = []
    for n in (1, 2, 3):
        rm, cm = 0 * identity, 0 * identity
        for k, (x, y) in enumerate(powers):
            weight = factorial(degree) // factorial(k) * (8 * scale)**(degree-k) * n**k
            rm += weight * x
            cm += weight * y
        centers.append([[isqrt(r*r + c*c) * scale // denom for r, c in zip(rr, cc, strict=True)]
                        for rr, cc in zip(rm, cm, strict=True)])
    # The five incident complex entries give generator error <= 10/scale.
    # The rounded generator has norm < 3 and stays skew-Hermitian. Taylor's
    # unitary remainder has no exponential prefactor. The two floors cost <= 2/scale.
    radius = ceil(Fraction(3 * 10, 8) + scale * Fraction(9, 8)**(degree+1) / factorial(degree+1) + 2)
    return np.array(centers, dtype=np.int64), radius


def _finite_shots(species, sources, tables):
    """Post hoc worst-case error bound for a two-law likelihood test, with ideal independent trials."""
    centers = []
    for source, table in zip(sources, tables, strict=True):
        if not np.issubdtype(np.asarray(source).dtype, np.integer):
            raise ValueError('the finite-shot comparator requires integer twelfths')
        moduli, radius = _amplitude_enclosure(species, tuple(map(int, source)))
        _close(moduli / _AMPLITUDE_SCALE, np.sqrt(table), 'the Born amplitudes miss their integer enclosure',
               radius / _AMPLITUDE_SCALE + 1e-14)
        centers.append(moduli)
    # Each independent setting contributes B=sum sqrt(pq) to the product
    # overlap. The probability of a wrong maximum-likelihood decision under
    # either simple law is <= product(B)^n <= exp(-n sum(1-B)).
    # 1-B = sum_b (sqrt(p_b)-sqrt(q_b))^2/2. Count every start and exposure.
    gaps = np.maximum(0, abs(centers[0] - centers[1]) - 2*radius)
    squared = sum(int(x)**2 for x in gaps.flat)
    if not squared:
        raise ArithmeticError('the full menus have overlapping amplitude enclosures throughout')
    repetitions = ceil(Fraction(461, 100) * (2 * _AMPLITUDE_SCALE**2) / squared)  # 4.61 > log(100)
    return {'repetitions_per_start_and_exposure_for_one_percent_error': repetitions,
            'total_independent_trials': repetitions * law.PORTS * len(EXPOSURES)}


def _cubic_from_generator(generator):
    a, b = np.asarray(law.CELL_SEAMS).T
    return 2 * np.imag(generator[b, a].conj() * (generator @ generator)[b, a])


def run():
    """Two retained coin outcomes, both observers and both species after the native write."""
    (a, b), before = flux_closure.crossing_fixture()
    curl, faces, _, _ = _geometry()
    p, q = int(a % law.PORTS), int(b % law.PORTS)
    reads = {}
    for coin in (0, 1):
        after = law.registered.native_event(before[0][p], before[1][q], coin)
        branch = {}
        for side, earlier, mouth, updated in zip(('giver', 'receiver'), before, (p, q), after, strict=True):
            raw = earlier.copy()
            raw[mouth] = updated
            exports = earlier - raw
            allocations = (earlier, raw + (law.PORTS - sum(raw)) / law.PORTS)
            twelfths = (12 * earlier, 12 * raw + 12 - sum(raw))
            by_species = {}
            for species in law.FRAMED:
                _close(flux_completion.completed_cost(species, earlier, 0 * exports),
                       flux_completion.uniform_cost(species, earlier), 'the controls disagree before the write')
                generators = (flux_completion.completed_cost(species, raw, exports),
                              flux_completion.uniform_cost(species, raw))
                tables = [port_tables(g) for g in generators]
                bound = source_error_bound(species)
                for source, generator, table in zip(allocations, generators, tables, strict=True):
                    exact = _cubic_from_generator(generator)
                    _close(exact, curl.T @ np.sin(_scale(species) * (faces @ source)) / 4,
                           'reciprocal coefficient disagrees with the oriented face effect')
                    _close(recover_source(species, exact), source, 'the cubic records lose their source')
                    cubic = reciprocal_coefficients(table)
                    _close(cubic, exact, 'three-exposure truncation exceeds the walk bound',
                           float(cubic_error_bound()))
                    estimate = source_from_tables(species, table)
                    _close(estimate, source, 'the sharp records miss their source bound', bound)
                if 2 * bound >= max(abs(allocations[0] - allocations[1])):
                    raise ArithmeticError('truncation permits overlapping source allocations')
                variation = 0.5 * abs(tables[0] - tables[1]).sum(axis=1)
                by_species[species.name] = {
                    'largest_total_variation_over_starts_by_exposure': variation.max(axis=1).round(10).tolist(),
                    'upper_bound_on_each_reconstructed_port_error': ceil(bound * 1e8) / 1e8,
                    'iid_discrimination': _finite_shots(species, twelfths, tables),
                }
            branch[side] = by_species
        reads[str(coin)] = branch
    return {'native_gateway_endpoints': [int(a), int(b)], 'coin_records': reads,
            'exposures': list(EXPOSURES), 'maximum_cubic_truncation_error': ceil(float(cubic_error_bound()) * 1e12) / 1e12}
