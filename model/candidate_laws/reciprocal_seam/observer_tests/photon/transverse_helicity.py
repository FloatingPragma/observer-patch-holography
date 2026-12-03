"""Discriminate spatial helicity from on-booking weak spin and scalar guide phase."""

import argparse
import json
from math import cos, pi, sin, sqrt
from pathlib import Path
import subprocess

import numpy as np

from ...coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ...experiments.neutral_current.native_preparation import TABLE_HASH
from ...level202_observer import file_hash
from .native_flight_timing import FOOTPRINT, PARTNER, RECEIVER, SOURCE, require, sources_draws


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / 'transverse-helicity.json'


def weak_controls(material, table_path):
    native = json.loads((HERE / 'native-flight-timing.json').read_text())
    require(native['footprint'] == FOOTPRINT and native['original_active_source'] == SOURCE
            and native['original_partner'] == PARTNER and native['booked_receiver'] == RECEIVER,
            'Wrong candidate booking')
    pins = {name: native['input_sha256'][name] for name in ('keys.u64', 'rows.u8', 'neighbors.u32')}
    for name, digest in pins.items():
        require(file_hash(material / name) == digest, f'Native material changed: {name}')
    require(file_hash(table_path) == TABLE_HASH == native['input_sha256']['native_response_table'],
            'Native detector calibration changed')
    keys = np.memmap(material / 'keys.u64', mode='r', dtype='<u8')
    rows = np.memmap(material / 'rows.u8', mode='r', dtype='u1').reshape(-1, 48)
    links = np.memmap(material / 'neighbors.u32', mode='r', dtype='<u4').reshape(-1, 3)
    ids = np.searchsorted(keys, [SOURCE, PARTNER, RECEIVER])
    require(np.array_equal(keys[ids], [SOURCE, PARTNER, RECEIVER]), 'Could not find the named native cells')
    src, peer, dst = rows[ids]
    a_idx, p_idx, r_idx = map(int, ids)
    require(src[2] == peer[2] == 2 and src[22] == 1 and peer[22] == 3
            and links[a_idx, src[3]] == p_idx and links[a_idx, src[23]] == r_idx,
            'Not the original granted formed-pair booking')
    return_slot, = np.flatnonzero(links[r_idx] == a_idx)
    chart, trial, packed_axes = (int(src[c]) for c in (24, 29, 34))
    a, b = packed_axes % 4, packed_axes // 4
    blob = table_path.read_bytes()
    correlations = np.frombuffer(blob, dtype='<f8', offset=NUMERIC_OFFSET + 8 * PROBABILITIES)
    raw = correlations.reshape(SPIN_SHAPE)[chart]
    require(np.max(abs(raw)) <= 1, 'Correlation outside the declared probability range')

    # Replay the released bits using the authenticated preparation draw.
    register = json.loads((HERE.parents[1] / 'runs/level202-r3000/level202-central.json').read_text())
    uniform, choice = sources_draws(register['base_seed'], SOURCE)
    require((a, b, trial) == (choice(52, 3), choice(53, 3), choice(32, 157)),
            'Recorded axis/word choices did not replay')
    active = [choice(54 + 2 * arm, 2) for arm in range(2)]
    original_partner = [v if uniform(55 + 2 * arm) < (1 + raw[trial, a, b, arm]) / 2 else 1 - v
                        for arm, v in enumerate(active)]
    packed_joint = [x | (y << 1) for x, y in zip(active, original_partner, strict=True)]
    copy_byte = 16 | (active[0] << 1) | active[1]
    require(src[35:37].tolist() == packed_joint and int(dst[37 + return_slot]) == copy_byte
            and peer[45:47].tolist() == [b, original_partner[0] | (original_partner[1] << 1)],
            'Original local reads did not replay')

    # Work at exact table probabilities, not new sampling. A source setting
    # changes P(same) but each arm draws the active sign independently of it.
    p_same = (1 + raw) / 2
    joint = np.empty((*raw.shape, 2, 2))
    joint[..., 0, 0] = joint[..., 1, 1] = p_same / 2
    joint[..., 0, 1] = joint[..., 1, 0] = (1 - p_same) / 2
    active_marginal = joint.sum(axis=-1)
    partner_marginal = joint.sum(axis=-2)
    require(np.array_equal(active_marginal, np.full_like(active_marginal, 0.5))
            and np.array_equal(partner_marginal, np.full_like(partner_marginal, 0.5)),
            'Unexpected source-dependent local weak distribution')

    # A rank-three joint response of the two weak-spin analyzers is a
    # positive control for angular sensitivity and a negative for spatial rank.
    matrices = raw.transpose(0, 3, 1, 2)
    fitted_ranks = np.linalg.matrix_rank(matrices)
    require(np.all(fitted_ranks == 3), 'Expected three weak-spin correlation components')
    delta = abs(raw[1:] - raw[:1])
    j, x, y, arm = (int(i) for i in np.unravel_index(delta.argmax(), delta.shape))
    strongest = float(delta[j, x, y, arm])
    return {
        'chart': chart,
        'original_word': trial,
        'original_active_and_partner_axes': [a, b],
        'original_joint_bytes': packed_joint,
        'received_active_copy_byte': copy_byte,
        'terminal_word_count_including_idle': raw.shape[0],
        'axis_pairs_per_word': raw.shape[1] * raw.shape[2],
        'native_arms': raw.shape[3],
        'native_word_axis_pair_arm_conditions': int(raw.size),
        'local_single_read_probabilities_for_sign_zero_and_one_at_either_end': [0.5, 0.5],
        'conditioned_booked_copy_bytes_16_to_19_probabilities': [0.25] * 4,
        'joint_weak_spin_matrix_ranks_at_all_words_and_arms': {'3': int(fitted_ranks.size)},
        'strongest_joint_control': {'word_vs_idle': j + 1, 'active_axis': x, 'partner_axis': y,
                                    'arm': arm, 'absolute_change_in_signed_correlation': round(strongest, 12)},
        'max_orthogonality_error': round(float(np.max(abs(matrices @ matrices.swapaxes(-2, -1) - np.eye(3)))), 16),
        'same_pulse_receiver_spatial_rotation_measured': False,
        'same_pulse_carrier_free_arrival_measured': False,
        'input_sha256': {**pins, 'native_response_table': TABLE_HASH},
    }


def scalar_guide(wasm):
    receipt = json.loads((HERE / 'carrier-sidebands.json').read_text())
    require(file_hash(wasm) == receipt['wasm_sha256'], 'Changed released material-wave engine')
    panel, = (row for row in receipt['panels'] if row['board'] == 'l202'
              and row['fixture'] == FOOTPRINT and row['size'] == 24)
    n = panel['size']
    require(len({(r['station'], r['port']) for r in panel['ports']}) == n
            and panel['ports'][0]['station'] == SOURCE, 'Wrong tagged LDC ring')

    # Independent diagonalization and internal translation-action rank.
    t = np.roll(np.eye(n), -1, axis=0)
    h = np.eye(n) - (t + t.T) / 2
    ks = 2 * pi * np.arange(n) / n
    phases = np.exp(1j * ks)
    fourier = np.exp(1j * np.outer(np.arange(n), ks)) / sqrt(n)
    np.testing.assert_allclose(t @ fourier, fourier * phases, atol=1e-13)
    ranks = [int(np.linalg.matrix_rank(t - lam * np.eye(n), tol=1e-12)) for lam in phases]
    require(all(r == n - 1 for r in ranks), 'Signed translation label has more than one channel')

    # The quarter-carrier admits an antiunitary alias: D conjugation preserves
    # the initial carrier, reverses the electric gate and sends H to 2I-H.
    d = (-1) ** np.arange(n)
    np.testing.assert_array_equal(d[:, None] * h * d, 2 * np.eye(n) - h)
    m = n // 4
    np.testing.assert_allclose(d * fourier[:, m].conj(), fourier[:, m], atol=1e-13)

    re_im = json.loads(subprocess.check_output(['node', HERE / 'carrier_sideband_kernel.mjs', wasm]))[str(n)]
    amp = np.asarray(re_im, dtype=float)
    amp = amp[..., 0] + 1j * amp[..., 1]
    initial = np.repeat(fourier.T[:, None, :], 3, axis=1)
    initial[:, 1, 0] *= 1j
    initial[:, 2, 0] *= -1j
    evolution = np.exp(-1j * np.outer(np.arange(9), 1 - np.cos(ks)))
    expected = np.fft.ifft(np.fft.fft(initial, axis=-1)[:, :, None, :] * evolution, axis=-1)
    error = float(np.max(abs(amp - expected)))
    require(error < 1e-9, 'Fourier replay disagrees with released material-wave engine')
    park, plus, minus = amp[m]
    same_density = float(np.max(abs(abs(plus) ** 2 - abs(minus) ** 2)))
    cross_plus, cross_minus = park.conj() * plus, park.conj() * minus
    even_in_phase = float(np.max(abs(cross_plus.real - cross_minus.real)))
    reversed_quadrature_error = float(np.max(abs(cross_plus.imag + cross_minus.imag)))
    nonzero_quadrature = float(np.max(abs(cross_plus.imag)))
    require(max(same_density, even_in_phase, reversed_quadrature_error) < 1e-9
            and nonzero_quadrature > 1e-6, 'Expected distinguishable Ramsey sign but a density alias')

    return {
        'port_count': n,
        'authenticated_guide_ports': panel['ports'],
        'signed_lattice_momentum_labels': n,
        'independent_complex_amplitudes_at_each_signed_lattice_momentum': 1,
        'quarter_carrier_and_reversed_momentum_mode_indices': [m, n - m],
        'compared_word_signs': [1, -1],
        'quarter_carrier_port_epoch_comparisons': int(plus.size),
        'max_abs_density_difference': round(same_density, 14),
        'max_abs_even_Ramsey_quadrature_difference': round(even_in_phase, 14),
        'max_abs_odd_Ramsey_quadrature_sum': round(reversed_quadrature_error, 14),
        'max_abs_nonzero_odd_Ramsey_quadrature': round(nonzero_quadrature, 12),
        'replayed_complex_amplitudes': int(amp.size),
        'max_Fourier_to_native_engine_absolute_error': round(error, 14),
        'wasm_sha256': file_hash(wasm),
    }


def detector_control():
    # This is a supplied, oriented spatial analyzer control. Its two-arm
    # quadrature interferometer need not be a diffraction or speed clock.
    vectors = np.array([[1, 1j, 0], [1, -1j, 0]], dtype=complex) / sqrt(2)
    s3 = 2 * np.imag(vectors[:, 0].conj() * vectors[:, 1])
    np.testing.assert_allclose(s3, [1, -1], atol=1e-14)
    angles = np.array([0, pi / 4, pi / 2])
    powers = np.abs(vectors[:, :2] @ np.array([np.cos(angles), np.sin(angles)])) ** 2
    np.testing.assert_allclose(powers, 0.5, atol=1e-14)
    theta = pi / 3  # Angle withheld from the sign calibration above.
    transverse_rotation = np.array([[cos(theta), -sin(theta)], [sin(theta), cos(theta)]])
    rel = (vectors[:, :2] @ transverse_rotation.T)[:, 0] / vectors[:, 0]
    np.testing.assert_allclose(rel, np.exp(-1j * theta * np.array([1, -1])), atol=1e-14)
    np.testing.assert_array_equal(np.abs(vectors[:, 2]) ** 2, [0, 0])
    # Blanking the longitudinal meter would also give a null on both hands.
    # A supplied pulse projecting on that meter has a unit response there.
    longitudinal = np.array([0, 0, 1], dtype=complex)
    np.testing.assert_array_equal(abs(longitudinal) ** 2, [0, 0, 1])
    return {'supplied_only': True, 'circular_signs_for_two_opposite_phases': [1, -1],
            'linear_powers_at_all_three_angles_for_both_hands': [0.5] * 3,
            'longitudinal_powers': [0, 0], 'longitudinal_sensitivity_control': 1,
            'held_out_active_rotation': 'pi/3', 'phase_shifts_in_units_of_rotation': [-1, 1]}


def run(material, tables, wasm):
    return {
        'schema': 'reciprocal-seam-v3.transverse-helicity.v1',
        'footprint': FOOTPRINT,
        'formed_pair': {'source': SOURCE, 'original_partner': PARTNER, 'booked_receiver': RECEIVER,
                        **weak_controls(material, tables)},
        'single_carrier_guide': scalar_guide(wasm),
        'spatial_analyzer_positive_control': detector_control(),
        'native_helicities_measured': None,
        'scope': 'Authenticated native weak detector and commissioned single-carrier guide on the LDC lead. '
                 'The actual readouts constrain weak-spin correlations and scalar sideband phase. '
                 'The two-helicity spatial analyzer is a supplied sensitivity control only.',
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('material', type=Path)
    parser.add_argument('tables', type=Path)
    parser.add_argument('wasm', type=Path)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = run(args.material, args.tables, args.wasm)
    if args.verify:
        require(result == json.loads(RECEIPT.read_text()), 'Transverse-helicity receipt changed')
    else:
        print(json.dumps(result, indent=2))
