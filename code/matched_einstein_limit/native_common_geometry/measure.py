"""Compare native clock and transmitted-pixel records on one head algebra.

The clock decoder is calibrated without images. A second native propagation
predicts image outcomes. Counts are explicitly synthetic draws from these laws.
"""

import argparse
import hashlib
import json
from fractions import Fraction
from itertools import permutations
from math import isqrt, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import null_space

from ..source_implication import signed_transfers as transfers
from ..source_implication.beam_response import measure as camera
from ..source_implication.full_algebra import station
from ..source_implication.full_algebra.reuse import full_clock

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SHOTS = 2**60
SEED = 38270931
ARITHMETIC_ALLOWANCE = 2e-12
WEIGHT_DENOMINATOR = 2**40
INTERCEPT_DENOMINATOR = 2**50
APPOINTMENTS = (1.0, 2.0, 4.0, 8.0)


def source_basis():
    """Coordinates of CLOCK_HISTORY.md, including the parity probability."""
    basis = station.directions()
    basis[-1] = np.stack((-np.eye(4) / 4, np.eye(4) / 4))
    return basis


def clock_calibration():
    path = Path(full_clock.__file__).with_suffix('.json')
    record = json.loads(path.read_text())
    data = record['affine_clock']
    denominator = int(data['denominator'])
    matrix = np.array([[int(v) / denominator for v in row] for row in data['numerators']])
    offset = np.array([int(v) / denominator for v in data['offset_numerators']])
    return record, matrix, offset, np.linalg.inv(matrix)


def independent_timestamps(board, route, record, strength=8):
    """Fresh floating propagation and first-hit recursion; no archived matrix used."""
    menus = []
    for parity in (False, True):
        bank = []
        for charge in (-1, 1):
            h = station.iso.ranging.generator(board, route, charge, strength, parity)
            u = station.iso.ranging.kernels(h, route, .5, 12)
            hits = {r: station.iso.ranging.first_hits(u, *r)
                    for r in permutations(range(4), 2)}
            effects = []
            for i, j, tick in record['kept_clock_bins']:
                e = np.zeros((4, 4), complex)
                for first in range(1, tick):
                    amplitude = hits[j, i][tick - first] @ hits[i, j][first]
                    e += amplitude.conj().T @ amplitude
                effects.append(e)
            bank.append(effects)
        menus.append(np.mean(bank, axis=0))
    return np.stack(menus, axis=1)


def mean_effects(board, route):
    menus = []
    for parity in (False, True):
        bank = []
        for charge in (-1, 1):
            h = station.iso.ranging.generator(board, route, charge, 8, parity)
            u = station.iso.ranging.kernels(h, route, .5, 12)
            bank.append(station.iso.effects(u, .5)[2])
        menus.append(np.mean(bank, axis=0))
    return np.stack(menus, axis=1) + 3 * np.eye(4)


def shared_source(effects):
    data = json.loads(Path(station.__file__).with_name('results.json').read_text())
    state = np.array(data['x_real']) + 1j * np.array(data['x_imag'])
    state = (state + state.conj().swapaxes(-1, -2)) / 2
    state /= np.trace(state, axis1=1, axis2=2).real.sum()
    right = transfers.right_coin(state)
    bloch = np.array([np.trace(right @ a).real for a in transfers.phase.AXES[1:]])
    axis = sum(v * a for v, a in zip(bloch, transfers.phase.AXES[1:], strict=True))
    axis /= np.linalg.norm(bloch)
    h = np.kron(np.eye(2), axis / 2)
    rotation = -1j * (h @ state - state @ h)
    left = np.trace(state.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
    product = np.stack([np.kron(block, right) for block in left])
    dephased = np.stack([state.sum(axis=0) / 2] * 2)
    jacobian = station.range_gradient(station.pair(effects, state))
    rotation_volume = (jacobian @ station.pair(effects, rotation))[1]
    tangents, summary = {}, {}
    for name, target in [('ordinary', dephased), ('overlap', product)]:
        raw = target - state
        angle = -(jacobian @ station.pair(effects, raw))[1] / rotation_volume
        matched = raw + angle * rotation
        area, volume = jacobian @ station.pair(effects, matched)
        entropy = -station.pair(matched[None], station.log_blocks(state))[0]
        tangents[name] = matched
        summary[name] = dict(rotation_per_unit=float(angle), area=float(area),
                             volume=float(volume), entropy=float(entropy))
    return state, tangents, summary, float(data['ordinary_eta'])


def calibrated_pixel_table(record, q):
    denominator = int(record['denominator'])
    panels = []
    for block in record['charges'][str(q)]:
        real = np.asarray(block['real'], dtype=object)
        imag = np.asarray(block['imag'], dtype=object)
        panels.append(real.astype(float) / denominator + 1j * imag.astype(float) / denominator)
    return np.asarray(panels)


def exact_pixel_coordinates(record, q):
    """Integer Pauli and tracial coefficients, denominator eight times wave unit²."""
    real = np.asarray([x['real'] for x in record['charges'][str(q)]], dtype=object)
    imag = np.asarray([x['imag'] for x in record['charges'][str(q)]], dtype=object)
    real = np.vectorize(int, otypes=[object])(real)
    imag = np.vectorize(int, otypes=[object])(imag)
    paulis = 2 * station.iso.basis(False)
    pre, pim = paulis.real.astype(int), paulis.imag.astype(int)
    target, baseline = [], []
    for y in range(5):
        for x in range(5):
            row = []
            for parity in (0, 1):
                row.extend(4 * int((real[parity, y, x] * a.T - imag[parity, y, x] * b.T).sum())
                           for a, b in zip(pre, pim, strict=True))
            traces = [int(np.trace(real[parity, y, x])) for parity in (0, 1)]
            row.append(2 * (traces[1] - traces[0]))
            target.append(row)
            baseline.append(sum(traces))
    denominator = 8 * int(record['denominator'])
    return np.asarray(target, dtype=object), baseline, denominator


def image_forecaster(pixel_record, q, calibration, matrix, offset, inverse):
    nums, baselines, denominator = exact_pixel_coordinates(pixel_record, q)
    target = nums.astype(float) / denominator
    baseline = np.array(baselines, dtype=float) / denominator
    proposed = target @ inverse
    weight_nums = np.rint(proposed * WEIGHT_DENOMINATOR).astype(np.int64)
    weights = weight_nums / WEIGHT_DENOMINATOR
    intercept_nums = np.rint((baseline - weights @ offset) * INTERCEPT_DENOMINATOR).astype(np.int64)
    intercept = intercept_nums / INTERCEPT_DENOMINATOR
    a_denominator = int(calibration['denominator'])
    a = [[Fraction(int(v), a_denominator) for v in row] for row in calibration['numerators']]
    b = [Fraction(int(v), a_denominator) for v in calibration['offset_numerators']]
    residual = []
    for row, intercept_num, target_num, target_baseline in zip(weight_nums, intercept_nums, nums, baselines, strict=True):
        w = [Fraction(int(v), WEIGHT_DENOMINATOR) for v in row]
        r = abs(Fraction(int(intercept_num), INTERCEPT_DENOMINATOR)
                + sum(v * z for v, z in zip(w, b, strict=True))
                - Fraction(int(target_baseline), denominator))
        for j, t in enumerate(target_num):
            r += abs(sum(v * ar[j] for v, ar in zip(w, a, strict=True)) - Fraction(int(t), denominator))
        residual.append(float(r))
    return weights, intercept, np.asarray(residual), weight_nums, intercept_nums


def mean_coordinates(record):
    data = record['mean_range_effects']
    raw = np.asarray(data['numerators'], dtype=object)
    raw = np.vectorize(int, otypes=[object])(raw)
    paulis = 2 * station.iso.basis(False)
    pre, pim = paulis.real.astype(int), paulis.imag.astype(int)
    numerators = []
    for blocks in raw:
        row = []
        for real, imag in blocks:
            row.extend(2 * int((real * a.T - imag * b.T).sum())
                       for a, b in zip(pre, pim, strict=True))
        row.append(int(np.trace(blocks[1, 0]) - np.trace(blocks[0, 0])))
        numerators.append(row)
    denominator = 4 * int(data['denominator'])
    return [[Fraction(n, denominator) for n in row] for row in numerators]


def sqrt_upper(value):
    scale = 10**30
    n = isqrt(value.numerator * scale**2 // value.denominator) + 1
    return Fraction(n, scale)


def exact_hidden_certificate(record, direction):
    matrix = mean_coordinates(record)
    center = np.array([[float(v) for v in row] for row in matrix])
    proposal = center.T @ np.linalg.inv(center @ center.T)
    scale = 2**36
    inverse = [[Fraction(round(v * scale), scale) for v in row] for row in proposal]
    residual = [[sum(row[k] * inverse[k][j] for k in range(31)) - int(i == j)
                 for j in range(12)] for i, row in enumerate(matrix)]
    norm = sqrt_upper(sum(v*v for row in inverse for v in row))
    error = Fraction(record['mean_range_effects']['operator_error_upper'])
    perturbation = 2 * error * sqrt_upper(Fraction(12 * 31))
    defect = sqrt_upper(sum(v*v for row in residual for v in row)) + perturbation * norm
    assert defect < Fraction(1, 1000)
    norm_inverse = norm / (1 - defect)
    d = [Fraction(float(v)) for v in direction]
    d_norm = sqrt_upper(sum(v*v for v in d))
    mean_residual = [sum(v*z for v, z in zip(row, d, strict=True)) for row in matrix]
    input_residual = sqrt_upper(sum(v*v for v in mean_residual))
    correction = norm_inverse * (input_residual + perturbation * d_norm)
    assert correction < Fraction(1, 10**6)
    readout_correction = Fraction(1, 16) * sqrt_upper(Fraction(8)) * correction
    return dict(right_inverse_defect_upper=float(defect),
                true_mean_right_inverse_norm_upper=float(norm_inverse),
                true_kernel_direction_correction_l2_upper=float(correction),
                pair_probability_correction_upper=float(readout_correction),
                meaning='An exact native mean-invisible direction exists within this certified coordinate distance of the supplied direction; every event-probability contrast changes by at most pair_probability_correction_upper.')


def hidden_pair(means, table, pixel_record):
    """A mean-range witness; entropy is absent from this selection criterion."""
    basis = source_basis()
    matrix = np.array([[float(v) for v in row] for row in mean_coordinates(pixel_record)])
    kernel = null_space(matrix, rcond=1e-11)
    targets = np.einsum('byxij,dbji->yxd', table, basis).real.reshape(25, 31)
    projections = targets @ kernel
    selected = int(np.argmax(np.linalg.norm(projections, axis=1)))
    direction = kernel @ projections[selected]
    direction /= np.linalg.norm(direction)
    direction = np.rint(direction * 2**40) / 2**40
    tangent = np.einsum('d,dbij->bij', direction, basis)
    center = np.stack([np.eye(4) / 8] * 2)
    step = 1 / 32
    certificate = exact_hidden_certificate(pixel_record, direction)
    return (center + step * tangent, center - step * tangent,
            dict(pixel=[selected // 5, selected % 5], direction=direction.tolist(),
                 coordinate_step=step, mean_matrix_singular_values=np.linalg.svd(matrix, compute_uv=False).tolist(),
                 mean_derivative_residual=float(max(abs(matrix @ direction))),
                 exact_native_kernel_certificate=certificate))


def acquire_timestamps(probabilities, bins, rng):
    counts = np.zeros(len(bins), dtype=np.int64)
    records = []
    for route in sorted({tuple(b[:2]) for b in bins}):
        rows = [i for i, b in enumerate(bins) if tuple(b[:2]) == route]
        p = probabilities[rows]
        bank = rng.multinomial(SHOTS, np.r_[p, 1 - p.sum()])
        counts[rows] = bank[:-1]
        records.append(dict(route=list(route), selected_rows=rows,
                            selected_counts=[int(x) for x in bank[:-1]],
                            other_or_timeout=int(bank[-1])))
    return counts.astype(float) / SHOTS, records


def acquire_image(probabilities, rng):
    records = [rng.multinomial(SHOTS, np.r_[p, 1 - p.sum()]) for p in probabilities.T]
    records = np.asarray(records)
    return records[:, :5].T.astype(float) / SHOTS, records.tolist()


def run():
    record, matrix, offset, inverse = clock_calibration()
    board = station.iso.pairing.formation.federation(1)
    route = station.iso.pairing.formation.region(board)
    rings = camera.screens(board, route)
    timestamps = independent_timestamps(board, route, record)
    means = mean_effects(board, route)
    state, tangents, source, eta = shared_source(means)
    pixel_record = json.loads((HERE / 'pixel_effects.json').read_text())
    images = {(q, t): camera.effects(board, route, rings, q, t)
              for t in APPOINTMENTS for q in (-1, 1)}
    pixel_comparison = max(float(np.max(abs(images[q, 4.0] - calibrated_pixel_table(pixel_record, q)))) for q in (-1, 1))
    assert pixel_comparison < 5e-14
    for q in (-1, 1):
        images[q, 4.0] = calibrated_pixel_table(pixel_record, q)
    pair_plus, pair_minus, witness = hidden_pair(means, images[-1, 4.0], pixel_record)
    source_stocks = {'reference': state, 'tracial': np.stack([np.eye(4) / 8] * 2),
                     'mean_hidden_plus': pair_plus, 'mean_hidden_minus': pair_minus,
                     'parity_swapped': state[::-1]}
    for name, d in tangents.items():
        source_stocks[name + '_small'] = state + 1e-7 * d
    for x in source_stocks.values():
        assert np.linalg.eigvalsh(x).min() > 0
        assert abs(np.trace(x, axis1=1, axis2=2).real.sum() - 1) < 1e-14
    scalar_probabilities = len(source_stocks) * (31 + 50)
    u = sqrt(log(2 * scalar_probabilities / .01) / (2 * SHOTS))
    rng = np.random.default_rng(SEED)
    calibration = record['affine_clock']
    actual_matrix = np.einsum('pbij,dbji->pd', timestamps, source_basis()).real
    actual_offset = station.pair(timestamps, np.stack([np.eye(4) / 8] * 2))
    clock_forward_center_error = 31 * np.max(abs(actual_matrix - matrix)) + np.max(abs(actual_offset - offset))
    bias = 31 * calibration['entry_error_upper'] + calibration['offset_error_upper']
    predictions, gains = {}, {}
    clocks_by_source = {name: station.pair(timestamps, x) for name, x in source_stocks.items()}
    clock_acquisitions = {name: acquire_timestamps(clocks, record['kept_clock_bins'], rng) for name, clocks in clocks_by_source.items()}
    max_prediction_error = max_count_residual = 0.0
    for q in (-1, 1):
        weights, intercept, residual, weight_nums, intercept_nums = image_forecaster(pixel_record, q, calibration, matrix, offset, inverse)
        norm1 = np.sum(abs(weights), axis=1)
        assert norm1.max() < 200
        native_score_error = norm1 * bias + residual + 1.9e-17 + ARITHMETIC_ALLOWANCE
        error = native_score_error + norm1 * clock_forward_center_error
        gains[str(q)] = dict(weight_l2_max=float(np.linalg.norm(weights, axis=1).max()),
                             population_error_allowance_max=float(error.max()),
                             native_clock_score_error_max=float(native_score_error.max()),
                             weights=weights.tolist(), intercept=intercept.tolist(),
                             weight_numerators=weight_nums.tolist(), weight_denominator=WEIGHT_DENOMINATOR,
                             intercept_numerators=intercept_nums.tolist(), intercept_denominator=INTERCEPT_DENOMINATOR,
                             exact_affine_residual_max=float(residual.max()))
        for name, x in source_stocks.items():
            clocks = clocks_by_source[name]
            actual = camera.probabilities(images[q, 4.0], x)
            pred = (weights @ clocks + intercept).reshape(5, 5)
            delta = float(np.max(abs(pred - actual)))
            assert np.all(abs(pred.ravel() - actual.ravel()) <= error)
            observed_clocks, clock_records = clock_acquisitions[name]
            observed_image, image_records = acquire_image(actual, rng)
            inferred = (weights @ observed_clocks + intercept).reshape(5, 5)
            count_error = error + (norm1 + 1) * u
            assert np.all(abs(inferred.ravel() - observed_image.ravel()) <= count_error)
            assert np.max(abs(observed_clocks - clocks)) <= u
            assert np.max(abs(observed_image - actual)) <= u
            max_prediction_error = max(max_prediction_error, delta)
            max_count_residual = max(max_count_residual, float(np.max(abs(inferred - observed_image))))
            predictions[f'{q}/{name}'] = dict(clock_probabilities=clocks.tolist(),
                image_probabilities=actual.tolist(), forecast=pred.tolist(),
                max_population_discrepancy=delta, timestamp_counts=clock_records,
                image_counts_by_emitter=image_records, count_forecast=inferred.tolist(),
                count_error_bound_max=float(count_error.max()))
    witness.update(mean_difference=float(np.max(abs(station.pair(means, pair_plus - pair_minus)))),
                   timestamp_difference=float(np.max(abs(station.pair(timestamps, pair_plus - pair_minus)))),
                   image_difference=float(np.max(abs(camera.probabilities(images[-1, 4.0], pair_plus - pair_minus)))),
                   minimum_eigenvalue=float(min(np.linalg.eigvalsh(pair_plus).min(), np.linalg.eigvalsh(pair_minus).min())))
    assert witness['mean_difference'] < 1e-12
    assert witness['timestamp_difference'] - witness['exact_native_kernel_certificate']['pair_probability_correction_upper'] > 9e-5
    assert witness['image_difference'] - witness['exact_native_kernel_certificate']['pair_probability_correction_upper'] > 1e-4
    ratios = {}
    expected = source['overlap']['area'] / source['ordinary']['area']
    for (q, t), table in images.items():
        base = camera.probabilities(table, state)
        slopes = {name: camera.area_derivative(base, camera.probabilities(table, d))
                  for name, d in tangents.items()}
        ratios[f'{q}/{t:g}'] = dict(image_area_derivatives=slopes,
                overlap_per_ordinary=slopes['overlap'] / slopes['ordinary'],
                radar_overlap_per_ordinary=expected,
                throughput=float(base.sum() / 5))
    # Changed dynamics retain alphabet, host, source and clock decoder.
    alternative_clocks = independent_timestamps(board, route, record, strength=4)
    changed = {}
    for q in (-1, 1):
        table = camera.effects(board, route, rings, q, 4., strength=4)
        weights = np.asarray(gains[str(q)]['weights'])
        intercept = np.asarray(gains[str(q)]['intercept'])
        actual = camera.probabilities(table, state)
        forecast = (weights @ station.pair(alternative_clocks, state) + intercept).reshape(5, 5)
        miss = float(np.max(abs(actual - forecast)))
        assert miss > 1000 * gains[str(q)]['population_error_allowance_max']
        changed[str(q)] = dict(max_pixel_discrepancy=miss, actual=actual.tolist(), forecast=forecast.tolist())
    actual_matrix = np.einsum('pbij,dbji->pd', timestamps, source_basis()).real
    actual_offset = station.pair(timestamps, np.stack([np.eye(4) / 8] * 2))
    paths = [Path(__file__), Path(full_clock.__file__).with_suffix('.json'),
             Path(station.__file__).with_name('results.json'), Path(camera.__file__),
             Path(station.iso.ranging.__file__), Path(transfers.__file__), HERE / 'pixel_effects.json']
    return dict(schema='oph.native-clock-image.v1', scope='One controlled 80-cell Interval Echo preparation and fixed clock programs; numerical population comparisons and explicitly synthetic finite counts.',
        source_commit='d1108910a827557d95858d0decd79e579af49b34',
        source_hashes={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        common_head_algebra='M4 direct sum M4; no inter-parity coherences',
        geometry_claim='No proper-area, photon, continuum, absolute-G or universal-gravity identification is supplied by the image forecast.',
        finite_source_center=dict(real=state.real.tolist(), imag=state.imag.tolist()),
        ordinary_area_gain=eta, conditional_inverse_gain=1 / (4 * eta),
        source_tangents=source, mean_hidden_witness=witness, image_transfer_ratios=ratios,
        independent_pixel_effect_comparison_max=pixel_comparison,
        pixel_calibration_error_per_effect=3e-19,
        arithmetic_allowance=ARITHMETIC_ALLOWANCE,
        arithmetic_assumptions='IEEE 754 binary64 round-to-nearest, no overflow; exact rational score residual; 31-term dot products and total absolute score below 200.',
        independent_clock_forward_center_error_bound=float(clock_forward_center_error),
        clock_matrix_comparison_max=float(np.max(abs(actual_matrix - matrix))),
        clock_offset_comparison_max=float(np.max(abs(actual_offset - offset))),
        image_forecasters=gains, held_predictions=predictions,
        maximum_population_prediction_discrepancy=max_prediction_error,
        maximum_synthetic_count_prediction_discrepancy=max_count_residual,
        synthetic_counts=dict(starts_per_route_or_emitter=SHOTS, seed=SEED,
                simultaneous_coverage=.99, scalar_frequency_count=scalar_probabilities,
                per_frequency_hoeffding_half_width=u, interpretation='Draws test the sampler; computed laws and calibrated forecast carry the model claim.'),
        changed_strength_four=changed)


def verify(actual, saved):
    assert actual['source_hashes'] == saved['source_hashes'], 'source binding changed'
    assert actual['maximum_population_prediction_discrepancy'] < 1e-10
    assert actual['mean_hidden_witness']['image_difference'] > 1e-4
    u = actual['synthetic_counts']['per_frequency_hoeffding_half_width']
    for name, row in actual['held_predictions'].items():
        stored = saved['held_predictions'][name]
        np.testing.assert_allclose(row['image_probabilities'], stored['image_probabilities'], rtol=0, atol=2e-11)
        np.testing.assert_allclose(row['clock_probabilities'], stored['clock_probabilities'], rtol=0, atol=2e-11)
        counts = np.zeros(31)
        for bank in stored['timestamp_counts']:
            values = [int(v) for v in bank['selected_counts']]
            assert min(values + [int(bank['other_or_timeout'])]) >= 0
            assert sum(values) + int(bank['other_or_timeout']) == SHOTS
            counts[bank['selected_rows']] = values
        observed = counts / SHOTS
        assert np.max(abs(observed - row['clock_probabilities'])) <= u
        camera_counts = np.asarray(stored['image_counts_by_emitter'], dtype=object)
        assert np.all(camera_counts >= 0)
        assert np.all(camera_counts.sum(axis=1) == SHOTS)
        measured = camera_counts[:, :5].T.astype(float) / SHOTS
        assert np.max(abs(measured - row['image_probabilities'])) <= u
        q = name.split('/')[0]
        calibrated = actual['image_forecasters'][q]
        w, intercept = np.asarray(calibrated['weights']), np.asarray(calibrated['intercept'])
        forecast = (w @ observed + intercept).reshape(5, 5)
        error = calibrated['population_error_allowance_max'] + (np.sum(abs(w), axis=1).max() + 1) * u
        assert np.max(abs(forecast - measured)) <= error
    for name, row in actual['image_transfer_ratios'].items():
        assert abs(row['overlap_per_ordinary'] - saved['image_transfer_ratios'][name]['overlap_per_ordinary']) < 1e-6
    for q, row in actual['changed_strength_four'].items():
        assert abs(row['max_pixel_discrepancy'] - saved['changed_strength_four'][q]['max_pixel_discrepancy']) < 1e-9


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='explicitly create or replace the research receipt')
    args = parser.parse_args()
    result = run()
    if args.write:
        (HERE / 'results.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    else:
        verify(result, json.loads((HERE / 'results.json').read_text()))
    print(json.dumps({key: result[key] for key in ('maximum_population_prediction_discrepancy',
        'maximum_synthetic_count_prediction_discrepancy', 'mean_hidden_witness', 'image_transfer_ratios')}, indent=2))
