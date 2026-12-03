"""Measure the rotation-invariant singlet return of the original formed weak pair.

Run from anywhere with --archive-root DIR where DIR contains the published level13
and level202 manifest.json, tables.json and detector-counts.npz. Omit the argument
to read those six small objects from the versioned public archive. Use --output
to save the receipt. Python, NumPy and SymPy are required.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import sys
from urllib.request import urlopen

import numpy as np
import sympy as sp


RER = Path(__file__).resolve().parents[5]
BASE = 'https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2'
MANIFEST_SHA = {
    'level13': 'bf4b660be12f455ac1774f7a977636dbcfdab7c16791db9be11e1398a2606ec0',
    'level202': '90b5418f0ba3b1da046d8363733dd4ebf91371cbf9040b54a0f233976bcd60e4',
}
CHART = 30
SIMULTANEOUS_PANELS = 2 * 7


def read_member(root, board, name):
    if root is not None:
        return (root / board / name).read_bytes()
    with urlopen(f'{BASE}/{board}/{name}', timeout=30) as response:
        return response.read()


def input_bundle(root, board):
    manifest_bytes = read_member(root, board, 'manifest.json')
    if sha256(manifest_bytes).hexdigest() != MANIFEST_SHA[board]:
        raise ValueError(f'Unexpected {board} manifest')
    manifest = json.loads(manifest_bytes)
    supplied = {}
    for name in ('tables.json', 'detector-counts.npz'):
        raw = read_member(root, board, name)
        if sha256(raw).hexdigest() != manifest['provenance']['metadata_sha256'][name]:
            raise ValueError(f'Invalid {board} {name} checksum')
        supplied[name] = raw
    return manifest, json.loads(supplied['tables.json']), supplied['detector-counts.npz']


def weak_space():
    sys.path.insert(0, str(RER))
    from model.experiments.joined_seam.current_epoch import oriented_cell_frames
    _, frame = oriented_cell_frames()
    norm_squared = frame[:, 0].dot(frame[:, 0])
    assert all(sp.simplify(frame[:, p].dot(frame[:, p]) - norm_squared) == 0 for p in range(12))
    # Each native weak turn is proportional to I+n.sigma. The traceless
    # directions span su(2), whose doublet commutant consists of c times I.
    assert frame.rank() == 3
    coefficients = sp.symbols('a b c d')
    observable = sp.Matrix(2, 2, coefficients)
    pauli = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1)]
    commutators = [entry for axis in pauli for entry in observable*axis - axis*observable]
    solutions = sp.linear_eq_to_matrix(commutators, coefficients)[0].nullspace()
    assert solutions == [sp.Matrix([1, 0, 0, 1])]
    singlet = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    projector = (sp.eye(4) - sum((sp.kronecker_product(a, a) for a in pauli), sp.zeros(4))) / 4
    assert projector == singlet * singlet.H
    coefficient_matrix = sp.Matrix(2, 2, singlet)
    assert coefficient_matrix * coefficient_matrix.H == sp.eye(2)/2
    held = sp.eye(5) / sp.sqrt(5)  # coefficient matrix of the held Choi reference
    weak = sp.diag(0, 0, 0, 1, 1)
    assert sp.trace(weak * held * held.H) == sp.Rational(2, 5)
    return frame, norm_squared


def groups(trials, frame, norm_squared):
    if trials[:25] != [[]] + [[[p, s]] for p in range(12) for s in (1, -1)]:
        raise ValueError('Unexpected signed port settings')
    cosine_squared = sp.simplify(sp.cos(sp.pi/12)**2)
    sine_squared = 1 - cosine_squared
    panels = [
        ('idle', [0], sp.Integer(1)),
        ('single_positive', list(range(1, 25, 2)), cosine_squared),
        ('single_negative', list(range(2, 25, 2)), cosine_squared),
        ('single_both_signs', list(range(1, 25)), cosine_squared),
    ]
    by_cosine = {}
    for i, trial in enumerate(trials[25:], 25):
        (p, sign_p), (q, sign_q) = trial
        assert sign_p == sign_q == 1 and p != q
        dot = sp.simplify(frame[:, p].dot(frame[:, q]) / norm_squared)
        by_cosine.setdefault(dot, []).append(i)
    assert {key: len(ids) for key, ids in by_cosine.items()} == {
        -sp.Integer(1): 12, -sp.sqrt(5)/5: 60, sp.sqrt(5)/5: 60,
    }
    for dot in sorted(by_cosine, key=float):
        # In a corrected return the native chart conjugates the whole pulse
        # word. Its trace is unchanged. A one-sided rotation of a singlet has
        # singlet return |Tr(U)/2|^2. Pauli multiplication gives this trace.
        predicted = sp.simplify((cosine_squared - sine_squared*dot)**2)
        panels.append(('two_pulses_axis_cosine_' + str(dot), by_cosine[dot], predicted))
    return panels


def estimate(n, equal, trials, predicted):
    n = n[trials, :]
    equal = equal[trials, :]
    if np.any(n == 0) or np.any(equal > n):
        raise ValueError('Aligned axis comparison missing or invalid')
    # The agreed signs measure E[s_i t_i] = 2 Pr(equal_i) - 1.
    # Equal-weight the three distinct matched axes for each trial, and
    # equal-weight the trials, irrespective of their realized sample sizes.
    fidelity = 1 - float(np.sum(equal / n)) / (2 * len(trials))
    width = math.sqrt(math.log(2*SIMULTANEOUS_PANELS / 0.05) *
                      float(np.sum(1 / n)) / (8 * len(trials)**2))
    return {
        'admitted_trial_settings': len(trials),
        'aligned_comparisons': int(n.sum()),
        'equal_records': int(equal.sum()),
        'singlet_return_from_measured_counts': fidelity,
        'simultaneous_95_interval': [max(0.0, fidelity - width), min(1.0, fidelity + width)],
        'predicted_singlet_return_exact': str(predicted),
        'predicted_singlet_return': float(predicted),
    }


def analysis(root):
    frame, norm_squared = weak_space()
    result = {}
    for board in MANIFEST_SHA:
        manifest, contract, blob = input_bundle(root, board)
        panels = groups(contract['trials'], frame, norm_squared)
        with np.load(BytesIO(blob), allow_pickle=False) as counts:
            n = counts['formed_n'][CHART].diagonal(axis1=1, axis2=2)
            equal = counts['formed_return_equal'][CHART].diagonal(axis1=1, axis2=2)
            measurements = {name: estimate(n, equal, ids, pred) for name, ids, pred in panels}
        pulse_count = contract['pulse_count_per_chart'][CHART]
        assert pulse_count % 2 == 0
        chart_ticks = 12 * (pulse_count // 2)
        result[board] = {
            'reporting_observers': manifest['owners'],
            'manifest': f'{BASE}/{board}/manifest.json',
            'manifest_sha256': MANIFEST_SHA[board],
            'detector_counts_sha256': manifest['provenance']['metadata_sha256']['detector-counts.npz'],
            'two_pulse_scheduled_hand_ticks_raw_corrected': [chart_ticks + 14, 2*chart_ticks + 14],
            'panels': measurements,
        }
    return {
        'release': '20261201-coupled-v2',
        'preparation': 'Original formed weak singlet halves after a booked crossing and return. Chart 30 is the common, dominant signed chart on the two archives. The three axes use distinct calibrated matched preparations.',
        'readout': 'Estimate the simultaneous-rotation-invariant singlet projector from the three corrected equal-axis comparison frequencies. This is a pooled conditional tomography result, not a direct projective measurement on each returned pair. Counts exclude declined and nonmatching measurements.',
        'uncertainty': 'Weighted Hoeffding with Bonferroni correction over seven panels on each of two boards. Bounds condition on settings, chart, admissions and independent simulated detector draws. Clipped to the physical [0,1] range.',
        'one_stock_operator_test': {
            'native_weak_traceless_axes_rank': 3,
            'complex_commutant_dimension': 1,
            'basis': 'I_2',
            'formed_half_reduced_density': 'I_2/2 before and after every local booked weak rotation',
            'held_code_weak_weight': 'The held five-level reference has reduced state I_5/5 and weak weight 2/5. Every registered one-stock unitary preserves that weight. Coherent held-code comparisons still detect rotations and relative block phases.',
            'fixed_reference_requirement': 'A genuine radial variation could change the weak amplitude relative to a separately fixed reference, or act on a collective scalar. Neither comparing vacancy with a prepared stock nor rescaling the whole ket implements that paired source.',
            'implication': 'A rotation-invariant single-half observable has constant expectation on this doublet. Rescaling the entire normalized ket is not an admitted physical preparation. This proof concerns one irreducible stock. Collective pair observables can vary.',
        },
        'boards': result,
        'physical_scope': 'The varying scalar comparison is singlet fidelity under a relative rotation of two weak stocks. The tested operations preserve the single-stock weak norm. The paired cosine groups share the same scheduled hand interval. The hand is set by the cell spectral gap and has no independently read W or Z rest-energy channel in these records. This experiment does not determine a neutral radial resonance, symmetry-breaking vacuum, physical spin or production of gauge-boson masses. It does not exclude other sources or multi-stock scalar modes.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive-root', type=Path, help='Local directory containing level13/ and level202/')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report = json.dumps(analysis(args.archive_root), indent=2, allow_nan=False) + '\n'
    if args.output is None:
        sys.stdout.write(report)
    else:
        args.output.write_text(report)


if __name__ == '__main__':
    main()
