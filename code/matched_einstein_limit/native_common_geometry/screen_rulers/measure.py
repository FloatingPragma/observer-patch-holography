"""An independently calibrated transverse material ruler, tested on held pixels.

Three independently ranged pixel pairs fix a two-dimensional affine ruler.
The other seven pairs are held. The angular control labels, source stock,
clock and native Hamiltonian are fixed before this calibration. Counts retain
every first return and timeout. A failure of the held comparison limits this
ruler assignment; it is not a general obstruction to emergent proper geometry.
"""

import argparse
from fractions import Fraction
import hashlib
import inspect
from itertools import combinations, permutations
import json
from math import log, sqrt
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy import sparse
import sympy as sp

from ...native_overlap_stress import measure as stress
from ...source_implication import signed_transfers
from ...source_implication.beam_response import measure as camera
from ...source_implication.full_algebra import certificate as source_certificate
from ...source_implication.full_algebra import native_precision as native
from ...source_implication.full_algebra.reuse import clock_history
from ..native_loop_coverage import measure as native_loops

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PAIR_ORDER = tuple(permutations(range(5), 2))
UNORDERED = tuple(combinations(range(5), 2))
TRAIN = ((0, 1), (0, 2), (1, 2))
HELD = tuple(pair for pair in UNORDERED if pair not in TRAIN)
SHOTS = 2**44
SEED = 72940317
ALPHA = .01
F = native.prior.FRAC
LABELS = [f'first_return_tick_{n}' for n in range(2, 13)] + ['timeout']
SCORES = np.array(list(range(2, 13)) + [12], dtype=float) / 4
# The full source target has certified HS radius 2e-7. This conservative trace
# bound uses sqrt(8)*2.01e-7, without taking the optional factor one-half.
SOURCE_TRACE_BOUND = float(np.nextafter(sqrt(8) * 2.01e-7, np.inf))


def source_stocks():
    stocks = stress.preparations()
    return {name: stocks[key] for name, key in
            (('reference', 'equilibrium'), ('ordinary_unread', 'ordinary'),
             ('independent_partner', 'pairing'))}


def integer_generator(board, route, charge, strength, odd):
    if strength == 8:
        return native.generator(board, route, charge, odd)
    assert strength == 0
    # The changed-contrast control is the same native contact law at strength
    # zero. Do not remove its parity-one term or replace it by a free scalar.
    formation = native.iso.ranging.formation
    h = formation.hamiltonian(board, route, charge, 0, center=False)
    if odd:
        delta = native.iso.ranging.parity_blocks(charge, 0, -1) - native.iso.ranging.parity_blocks(charge, 0, 1)
        ends = sorted(route[:2])
        for i in range(2):
            for j in range(2):
                block = np.kron(delta[i + 1, j + 1] - int(i == j) * delta[0, 0], np.eye(2))
                dyad = sparse.csr_matrix(([1], ([ends[i]], [ends[j]])), shape=(board.n, board.n))
                h += sparse.kron(dyad, block, format='csr')
    twice = 2 * h
    np.testing.assert_array_equal(twice.data, np.rint(twice.data))
    out = twice.astype(np.int64)
    center = (int(out.diagonal().min()) + int(out.diagonal().max())) // 2
    out -= center * sparse.eye(out.shape[0], dtype=np.int64, format='csr')
    assert int(abs(out).sum(axis=1).max()) < 64
    assert (out - out.T).nnz == 0
    # Verify the independently exposed general native generator, modulo its
    # irrelevant global scalar. First-return probabilities ignore that scalar.
    direct = native.iso.ranging.generator(board, route, charge, 0, odd)
    difference = out / 2 - direct
    diagonal = difference.diagonal()
    assert np.max(abs(diagonal - diagonal[0])) < 1e-12
    assert (difference - sparse.diags(diagonal)).nnz == 0
    return out


def spectator_checks():
    """Check right-head factorization directly in the actual integer generator."""
    board = native.iso.pairing.formation.federation(1)
    route = native.iso.pairing.formation.region(board)
    checks = []
    for strength in (0, 8):
        for charge in (-1, 1):
            for odd in (False, True):
                h = integer_generator(board, route, charge, strength, odd)
                off = np.count_nonzero(h[::2, 1::2].data) + np.count_nonzero(h[1::2, ::2].data)
                defect = np.count_nonzero((h[::2, ::2]-h[1::2, 1::2]).data)
                if strength == 0:
                    assert off == defect == 0
                else:
                    assert off + defect > 0
                checks.append(dict(strength=strength, charge=charge, odd=odd,
                                   right_head_off_diagonal_entries=int(off),
                                   right_head_diagonal_block_difference_entries=int(defect),
                                   right_spectator_factorization=bool(off == defect == 0)))
    return checks


def kernel_receipt(h, ports, coefficients):
    # Decimal integer caches only; this is an accelerator for full regeneration.
    ids = camera.indices(ports)
    payload = (h.data.tobytes() + h.indices.tobytes() + h.indptr.tobytes()
               + ids.tobytes() + Path(native.__file__).read_bytes()
               + Path(native.prior.__file__).read_bytes())
    key = hashlib.sha256(payload).hexdigest()
    path = Path('/tmp') / f'oph_screen_ruler_kernels_{key}.npz'
    if path.exists():
        x = np.load(path)['kernels']
        return np.array([int(v) for v in x.flat], dtype=object).reshape(x.shape)
    u = native.kernel_panels(h, ids, coefficients)
    np.savez_compressed(path, kernels=np.array(u, dtype='U40'))
    return u


def outcome_effects(samples, first, second):
    out = clock_history.first_hits(samples, first, second)
    back = clock_history.first_hits(samples, second, first)
    identity = np.stack((F * np.eye(4, dtype=object), np.zeros((4, 4), dtype=object)))
    effects = []
    for n in range(2, 13):
        e = np.zeros((2, 4, 4), dtype=object)
        for t in range(1, n):
            a = native.prior.multiply(back[n - t], out[t])
            e += native.prior.multiply(native.prior.adjoint(a), a)
        effects.append(e)
    effects.append(identity - sum(effects))
    raw = np.asarray(effects, dtype=float) / F
    values = raw[:, 0] + 1j * raw[:, 1]
    values = (values + values.conj().swapaxes(-1, -2)) / 2
    eps, _ = clock_history.timing_error(12)
    error = 11 * float(eps) + 1e-13  # covers the quiet complement as well
    assert np.linalg.eigvalsh(values).min() > -error
    assert np.linalg.norm(values.sum(axis=0) - np.eye(4), ord=2) < 1e-13
    return values, error


def bindings():
    paths = [Path(__file__), Path(stress.__file__), Path(signed_transfers.__file__),
             Path(signed_transfers.phase.__file__), Path(source_certificate.__file__),
             Path(native.__file__), Path(native.prior.__file__),
             Path(inspect.getsourcefile(native.prior.integer_flight)),
             Path(native.iso.__file__), Path(native.iso.ranging.__file__),
             Path(native.iso.ranging.formation.__file__),
             Path(native.iso.ranging.formation.emission.__file__),
             Path(native.iso.ranging.formation.emission.LAW.__file__),
             Path(native.__file__).with_name('station.py'),
             Path(native.__file__).with_name('results.json'), Path(clock_history.__file__),
             Path(stress.preparations.__code__.co_filename), Path(camera.__file__),
             Path(native_loops.__file__)]
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def generate():
    stocks = source_stocks()
    for state in stocks.values():
        assert np.linalg.eigvalsh(state).min() > .019
        assert abs(np.trace(state, axis1=-2, axis2=-1).sum() - 1) < 1e-13
    board = native.iso.pairing.formation.federation(1)
    route = native.iso.pairing.formation.region(board)
    rings = camera.screens(board, route)
    co = native.prior.weights()
    records = []
    rng = np.random.default_rng(SEED)
    for strength in (0, 8):
        for charge in (-1, 1):
            menus = {name: np.zeros((2, 20, 12)) for name in stocks}
            max_error = 0.
            for odd in (False, True):
                print(f'Native screen kernels: strength={strength}, charge={charge}, odd={odd}', flush=True)
                h = integer_generator(board, route, charge, strength, odd)
                u = kernel_receipt(h, np.r_[rings[0], rings[1]], co)
                for side in (0, 1):
                    for index, (i, j) in enumerate(PAIR_ORDER):
                        effect, error = outcome_effects(u, 5 * side + i, 5 * side + j)
                        max_error = max(max_error, error)
                        for name, state in stocks.items():
                            menus[name][side, index] += np.einsum('nij,ji->n', effect, state[int(odd)]).real
            for name, probabilities in menus.items():
                assert probabilities.min() > -1e-13
                assert np.max(abs(probabilities.sum(axis=-1) - 1)) < 1e-13
                # Explicitly retain the tiny arithmetic complement adjustment;
                # it is separately dominated by the native error allowance.
                adjusted = probabilities.copy()
                adjustment = 1 - adjusted.sum(axis=-1)
                adjusted[..., -1] += adjustment
                assert adjusted.min() >= 0
                counts = np.array([[rng.multinomial(SHOTS, p).tolist() for p in side]
                                   for side in adjusted], dtype=np.int64)
                records.append(dict(strength=strength, charge=charge, stock=name,
                                    probabilities=probabilities.tolist(),
                                    counts=counts.tolist(), arithmetic_complement_adjustment=adjustment.tolist(),
                                    outcome_probability_error_upper=max_error,
                                    mean_range_error_upper=float(SCORES.sum() * max_error)))
    return dict(scope='Independent native material-screen triangle calibration and seven held pixel-pair checks. No proper affine screen, photon, area or curvature is assumed.',
                head='RER d1108910a827557d95858d0decd79e579af49b34 with separately hashed working-tree inputs',
                board_cells=board.cells, source_ports=list(route), screens=[list(p) for p in rings],
                clock_mesh='1/2', deadline=6, range_score='half the roundtrip exchange time, capped at3; every timeout retained',
                labels=LABELS, ordered_pairs=[list(p) for p in PAIR_ORDER],
                bearing_numerators=camera.PIXELS.tolist(), bearing_denominator=camera.UNIT,
                calibration_pairs=[list(p) for p in TRAIN], held_pairs=[list(p) for p in HELD],
                starts_per_directed_pair=SHOTS, seed=SEED,
                counts_scope='Synthetic independent native outcome counts; no laboratory acquisition or prospective registration claimed.',
                source_reference_HS_radius='2e-7', conservative_source_trace_bound=SOURCE_TRACE_BOUND,
                source_stock_trace_multipliers={'reference': 1, 'ordinary_unread': 1, 'independent_partner': 2},
                right_spectator_checks=spectator_checks(),
                records=records, sha256=bindings())


def interval(value):
    if isinstance(value, Fraction):
        return iv.mpf(value.numerator) / value.denominator
    return iv.mpf(str(value))


def bounds(value):
    return [float(np.nextafter(float(value.a), -np.inf)),
            float(np.nextafter(float(value.b), np.inf))]


def rational_design():
    b = [[Fraction(int(v), camera.UNIT) for v in row] for row in camera.PIXELS]
    design = []
    for i, j in TRAIN:
        x, y = (b[j][k] - b[i][k] for k in (0, 1))
        design.append([x*x, 2*x*y, y*y])
    inverse = sp.Matrix(design).inv()
    return b, [[Fraction(v) for v in row] for row in inverse.tolist()]


def screen_fit(ranges):
    """The three calibration pairs alone set the affine ruler.

    The global five-point bound requires no bearing assignment. Centering an
    equilateral squared-distance-nine matrix gives 4.5I on its four-dimensional
    centered subspace. A row-sum perturbation bound preserves that rank.
    """
    b, inverse = rational_design()
    d2 = [[ranges[i][j] * ranges[j][i] if i != j else interval(0)
           for j in range(5)] for i in range(5)]
    trained = [d2[i][j] for i, j in TRAIN]
    coefficients = [sum(interval(w) * q for w, q in zip(row, trained, strict=True)) for row in inverse]
    xx, xy, yy = coefficients
    determinant = xx*yy - xy**2
    assert xx.a > 0 and determinant.a > 0
    triangle_det = trained[0] * trained[1] - ((trained[0]+trained[1]-trained[2])/2)**2
    assert triangle_det.a > 0
    triangle_area = iv.sqrt(triangle_det) / 2
    angle_cosine = (trained[0] + trained[1] - trained[2]) / (2 * iv.sqrt(trained[0]*trained[1]))
    held = []
    for i, j in HELD:
        x, y = (b[j][k] - b[i][k] for k in (0, 1))
        predicted_squared = interval(x*x)*xx + 2*interval(x*y)*xy + interval(y*y)*yy
        assert predicted_squared.a > 0
        predicted, observed = iv.sqrt(predicted_squared), iv.sqrt(d2[i][j])
        difference = predicted - observed
        gap = max(0., float(difference.a), float((-difference).a))
        held.append(dict(pair=[i, j], predicted_length=bounds(predicted), measured_length=bounds(observed),
                         disjoint_interval_gap_lower=float(np.nextafter(gap, -np.inf)) if gap else 0.))
    max_row = max(sum(abs(d2[i][j] - 9).b for j in range(5) if i != j) for i in range(5))
    centered_gram_lower = interval('4.5') - max_row / 2
    gram_bounds = bounds(centered_gram_lower)
    squared_error_floor = iv.mpf([max(0., gram_bounds[0]), max(0., gram_bounds[1])]) / 2
    # For every true capped range d<=3, |d'²-d²|<=e(6+e) if |d'-d|<=e.
    length_error_floor = iv.sqrt(9+squared_error_floor) - 3
    return dict(triangle_area=bounds(triangle_area), triangle_angle_cosine=bounds(angle_cosine),
                affine_metric_coefficients=[bounds(x) for x in coefficients],
                area_scale_per_bearing_area=bounds(iv.sqrt(determinant)),
                held=held, largest_held_gap_lower=max(h['disjoint_interval_gap_lower'] for h in held),
                centered_gram_all_four_directions_lower=bounds(centered_gram_lower),
                any_flat_2D_squared_distance_max_error_floor=bounds(squared_error_floor),
                any_flat_2D_length_max_error_floor=bounds(length_error_floor))


def analyze(saved):
    assert saved['sha256'] == bindings(), 'Changed native or source ancestry'
    assert saved['labels'] == LABELS and saved['ordered_pairs'] == [list(p) for p in PAIR_ORDER]
    assert saved['calibration_pairs'] == [list(p) for p in TRAIN]
    assert saved['held_pairs'] == [list(p) for p in HELD]
    assert saved['starts_per_directed_pair'] == SHOTS and saved['seed'] == SEED
    assert saved['bearing_numerators'] == camera.PIXELS.tolist()
    assert saved['bearing_denominator'] == camera.UNIT
    assert saved['right_spectator_checks'] == spectator_checks()
    stocks = source_stocks()
    left = [np.trace(x.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
            for x in (stocks['reference'], stocks['independent_partner'])]
    marginal_error = float(np.linalg.norm(left[0]-left[1]))
    assert marginal_error < 1e-13
    iv.dps = 40
    panels = len(saved['records']) * 2 * 20
    assert panels == 480
    radius = float(np.nextafter(2.5 * sqrt(log(2*panels/ALPHA)/(2*SHOTS)) * (1+1e-12), np.inf))
    rows = []
    lookup = {}
    probability_lookup = {}
    for record in saved['records']:
        p = np.array(record['probabilities'])
        counts = np.array(record['counts'], dtype=np.int64)
        assert p.shape == counts.shape == (2, 20, 12)
        assert np.all(counts >= 0) and np.all(counts.sum(axis=-1) == SHOTS)
        assert p.min() >= 0 and np.max(abs(p.sum(axis=-1)-1)) < 2e-13
        adjustment = np.array(record['arithmetic_complement_adjustment'])
        np.testing.assert_allclose(adjustment, 1 - p.sum(axis=-1), rtol=0, atol=1e-16)
        assert abs(adjustment).max() < 1e-13
        expected = p @ SCORES
        read = counts @ SCORES / SHOTS
        assert np.max(abs(read-expected)) <= radius
        mult = saved['source_stock_trace_multipliers'][record['stock']]
        source_error = 3 * SOURCE_TRACE_BOUND * mult
        total = float(np.nextafter(radius + record['mean_range_error_upper'] + source_error, np.inf))
        assert record['outcome_probability_error_upper'] < 1e-11
        probability_lookup[record['strength'], record['charge'], record['stock']] = p
        for side in (0, 1):
            ranges = [[interval(0) for _ in range(5)] for _ in range(5)]
            population_ranges = [[interval(0) for _ in range(5)] for _ in range(5)]
            for index, (i, j) in enumerate(PAIR_ORDER):
                # Scores are multiples of 1/4, making this count center rational.
                score_numerator = int(counts[side, index] @ np.array(list(range(2, 13)) + [12], dtype=np.int64))
                center = interval(Fraction(score_numerator, 4*SHOTS))
                ranges[i][j] = center + iv.mpf([-1, 1]) * interval(total)
                population_ranges[i][j] = interval(float(expected[side, index]))
            fit = screen_fit(ranges)
            population = screen_fit(population_ranges)
            assert fit['largest_held_gap_lower'] > 3.7
            assert fit['any_flat_2D_length_max_error_floor'][0] > .3
            row = dict(strength=record['strength'], charge=record['charge'], stock=record['stock'], side=side,
                             count_score_error_99=radius, source_range_allowance=source_error,
                             total_range_error=total,
                             minimum_return_coverage=float(1-p[side, :, -1].max()),
                             maximum_return_coverage=float(1-p[side, :, -1].min()),
                             triangle_and_held_ruler=fit,
                             admitted_source_center_population=population)
            rows.append(row)
            key = (record['strength'], record['charge'], record['stock'], side)
            assert key not in lookup
            lookup[key] = (row, read[side])
    assert len(lookup) == 24
    comparisons = []
    blank_normalized = []
    for strength in (0, 8):
        for charge in (-1, 1):
            for side in (0, 1):
                ref, ref_means = lookup[strength, charge, 'reference', side]
                for stock in ('ordinary_unread', 'independent_partner'):
                    row, means = lookup[strength, charge, stock, side]
                    intervals = [interval(float(x-y)) + iv.mpf([-1, 1]) * interval(row['total_range_error']+ref['total_range_error'])
                                 for x, y in zip(means, ref_means, strict=True)]
                    resolved = [index for index, band in enumerate(intervals) if band.a > 0 or band.b < 0]
                    area_change = iv.mpf(row['triangle_and_held_ruler']['triangle_area']) - iv.mpf(ref['triangle_and_held_ruler']['triangle_area'])
                    comparisons.append(dict(strength=strength, charge=charge, side=side, source_change=stock,
                                            directed_range_contrast_intervals=[bounds(x) for x in intervals],
                                            directed_resolved_count=len(resolved),
                                            resolved_route_indices=resolved,
                                            candidate_triangle_area_change=bounds(area_change)))
    for stock in ('reference', 'ordinary_unread', 'independent_partner'):
        for side in (0, 1):
            ratios = []
            for charge in (-1, 1):
                full = iv.mpf(lookup[8, charge, stock, side][0]['triangle_and_held_ruler']['triangle_area'])
                blank = iv.mpf(lookup[0, charge, stock, side][0]['triangle_and_held_ruler']['triangle_area'])
                ratios.append(full/blank)
            blank_normalized.append(dict(stock=stock, side=side,
                                         vacancy_candidate_area_ratio=bounds(ratios[0]),
                                         excess_candidate_area_ratio=bounds(ratios[1]),
                                         excess_minus_vacancy_ratio=bounds(ratios[1]-ratios[0])))
    # A parked carrier has exactly one timeout outcome. This exposes the same
    # misleading triangle construction without any successful propagation.
    parked = [[interval(3 if i != j else 0) for j in range(5)] for i in range(5)]
    parked_fit = screen_fit(parked)
    exact_null_residual = max(float(np.max(abs(probability_lookup[0, q, 'reference']-
                                             probability_lookup[0, q, 'independent_partner']))) for q in (-1, 1))
    assert exact_null_residual < 1e-13
    # Arithmetic positive control only: these prescribed Euclidean ranges are
    # not emitted by the native carrier and earn no physical/model credit.
    b, _ = rational_design()
    euclidean = [[interval(0) for _ in range(5)] for _ in range(5)]
    for i, j in UNORDERED:
        x, y = (b[j][k]-b[i][k] for k in (0, 1))
        length = iv.sqrt(interval(x*x + Fraction(2, 5)*x*y + Fraction(4, 5)*y*y))
        euclidean[i][j] = euclidean[j][i] = length
    positive_decoder = screen_fit(euclidean)
    assert positive_decoder['largest_held_gap_lower'] == 0
    assert positive_decoder['any_flat_2D_length_max_error_floor'][0] <= 0
    return dict(scope=saved['scope'], starts_per_directed_pair=SHOTS, directed_panels=panels,
                total_synthetic_starts=panels*SHOTS, confidence='Simultaneous99% Hoeffding bound on all480 directed mean-range scores, plus separate native and source allowances.',
                calibration='Each source/charge/contrast panel may have its own ruler, fixed by only three pairs0–1,0–2,1–2. Seven other pairs test that ruler; the entropy and optical image never set it.',
                rows=rows, parked_control=parked_fit,
                native_parked_matrix_checks=native_loops.parked_control(),
                arithmetic_positive_control=dict(scope='Prescribed Euclidean decoder check only, not a native emergence observation.',
                    metric=[[1, .2], [.2, .8]], result=positive_decoder),
                matched_source_comparisons=comparisons,
                independently_blank_normalized_candidate_areas=blank_normalized,
                overlap_record_control=dict(integer_generator_checks=saved['right_spectator_checks'],
                    conditional_left_marginal_center_error=marginal_error,
                    zero_contrast_maximum_reference_product_probability_residual=exact_null_residual,
                    finite_implication='At contrast0 H=H_mobile,left tensor I_right exactly. Orbital target projections share this factorization, hence every first-arrival instrument is blind to right-head correlations at fixed conditional left marginal. The pairing intervention preserves that marginal. Contrast8 breaks the factorization; its resolved collar clock changes are material records of the inter-head correlation.',
                    gravity_scope='This proves the tested correlation-dependent material readout and exact null control, not its missing proper-area/stress/ordinary-G implication.'),
                constructive_credit='Each material triangle has positive ranged area/angle in its Euclidean triangle realization, with finite count/source uncertainty. This is an operational triangle decoder, not an independently verified proper area.',
                held_result='All24 five-pixel panels reject their held affine-plane ruler; the failure also occurs in the native zero-contrast control. The basis-free five-point bound excludes any exact flat two-dimensional embedding at the stated calibrated exchange-clock rates.',
                geometric_scope='Finite broad-angle/censored material ranges need not form a flat physical screen. A curved screen, other clock/source calibration or controlled proper refinement requires its own measured map; no general native-gravity no-go follows.',
                first_missing_interface='A source-independent transport/radial calibration that converts successful material records and physically tagged transverse displacements into the same proper-region ruler, with an independently controlled refinement error. Replacing timeouts by distances or using an angular camera determinant alone does not provide it.',
                calibration_sha256=hashlib.sha256((json.dumps(saved, indent=2, allow_nan=False)+'\n').encode()).hexdigest(),
                source_sha256=saved['sha256'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    cp, rp = HERE / 'calibration.json', HERE / 'results.json'
    if args.write:
        saved = generate()
        cp.write_text(json.dumps(saved, indent=2, allow_nan=False)+'\n')
        rp.write_text(json.dumps(analyze(saved), indent=2, allow_nan=False)+'\n')
    else:
        result = analyze(json.loads(cp.read_text()))
        assert result == json.loads(rp.read_text()), 'Frozen screen-ruler replay differs'
        print(json.dumps(result, indent=2, allow_nan=False))
