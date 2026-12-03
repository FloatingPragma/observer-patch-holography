"""Measure the native binary lift on matched lower-stock receipts at Level 202.

From the research checkout, run
.venv/bin/python model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/electron_decision/spin_measurement/weak_lift.py --verify
Use --write to regenerate the companion weak-lift.json.
"""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p / 'Lean' / 'Geometry').is_dir())
sys.path.insert(0, str(RESEARCH))
from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames
from model.candidate_laws.reciprocal_seam.openwave.row_01.regional_moments import calibrated_turns


def load(path):
    raw = path.read_bytes()
    return json.loads(raw), sha256(raw).hexdigest()


def rotation_from_chart(frame, permutation, independent_axes):
    start = frame[:, independent_axes]
    finish = frame[:, [permutation[k] for k in independent_axes]]
    rotation = (finish * start.inv()).applyfunc(sp.simplify)
    assert all(sp.simplify(c) == 0 for c in rotation * frame - frame[:, permutation])
    assert sp.simplify(rotation.det()) == 1
    return rotation


def actual_weak_turns(frame, opposite):
    """Antipodal actual port pulses at exposures +2π/5 and −2π/5."""
    basis = np.array(frame, dtype=float)
    basis /= np.linalg.norm(basis, axis=0)
    theta = 2 * np.pi / 5
    pauli = np.array([np.array(m, dtype=complex) for m in PAULI])
    projections = [(np.eye(2) + np.einsum('i,ijk->jk', n, pauli))/2 for n in basis.T]
    return [(np.eye(2) + np.expm1(1j*theta)*projections[q])
            @ (np.eye(2) + np.expm1(-1j*theta)*projections[p])
            for p, q in opposite]


def lift(native_turns, word):
    matrix = np.eye(2, dtype=complex)
    for port in word:
        matrix = native_turns[port] @ matrix
    return matrix


def read():
    parent = HERE.parent
    identity, identity_sha = load(parent / 'identity.json')
    chamber, chamber_sha = load(parent / 'chamber.json')
    certificate, certificate_sha = load(
        RESEARCH / 'model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json')
    assert chamber['fixture'] == identity['component_id'] == 4293383343
    named = [chamber['source'][0], chamber['partner'][0], chamber['receiver'][0]]
    assert named == identity['original_source_partner_receiver']
    terminal = identity['properties']['original_terminal']
    assert terminal['incoming_byte'] == 18 and terminal['branch'] == 'lower'
    _, _, charges = calibrated_turns()
    assert list(charges[1:6]) == [1, 1, 1, 0, -3]
    slow, weak = oriented_cell_frames()
    axes = next(indices for indices in combinations(range(12), 3)
                if sp.simplify(slow[:, indices].det()) != 0)
    pauli = [np.array(m, dtype=complex) for m in PAULI]
    native = actual_weak_turns(weak, certificate['two_pulse_vertex_generators'])
    records = []
    for row in certificate['port_maps_and_native_word_witnesses']:
        perm = row['map']
        a = rotation_from_chart(slow, perm, axes)
        b = rotation_from_chart(weak, perm, axes)
        assert (a.xreplace({sp.sqrt(5): -sp.sqrt(5)}) - b).applyfunc(sp.simplify).is_zero_matrix
        # Use the native compiled word to independently verify the physical pulses'
        # action on every weak analyzer. Both signs give the same three axes.
        words = row['vertex_generator_words']
        first, second = [lift(native, word) for word in words]
        np.testing.assert_allclose(first, -second, atol=5e-13)
        for j in range(3):
            rotated = sum(float(b[i,j])*pauli[i] for i in range(3))
            np.testing.assert_allclose(first @ pauli[j] @ first.conj().T, rotated, atol=5e-13)
        records.append((a, b, words, first))
    fixed = [(a,b,words) for a,b,words,_ in records if b[2,2] == 1]
    assert len(fixed) == 2
    assert all(b == sp.eye(3) or b == sp.diag(-1,-1,1) for _,b,_ in fixed)
    charge_hist = Counter(str(sp.simplify((1+b[2,2])/2)) for _,b,_,_ in records)
    ax, ay = sp.diag(1,-1,-1), sp.diag(-1,1,-1)
    _, _, xwords, xturn = next(r for r in records if r[0] == ax and r[1] == ax)
    _, _, ywords, yturn = next(r for r in records if r[0] == ay and r[1] == ay)
    # The chart half turns x and y commute. Their weak lifts are proportional
    # to Pauli X and Y. Scalar rephasings cancel in the opposite-order fringe.
    assert ax*ay == ay*ax and PAULI[0]*PAULI[1] == -PAULI[1]*PAULI[0]
    np.testing.assert_allclose(xturn @ yturn, -yturn @ xturn, atol=5e-13)
    down = np.array([0,1], dtype=complex)
    for u,v in ((xturn,yturn), (yturn,xturn)):
        assert abs((u @ down)[1]) < 5e-13 and abs((v @ u @ down)[0]) < 5e-13
    # A held charge-conserving reference path comparing XY and YX, on the
    # same final lower stock. Coherence is preserved between the two turns.
    order_bright = np.linalg.norm((xturn@yturn + yturn@xturn)@down)**2 / 4
    assert order_bright < 1e-24
    a,b,words,u = next(r for r in records if [2] in r[2])
    assert weak[2,2] == slow[2,2] == 0
    assert sp.simplify(a.trace() - (1+sp.sqrt(5))/2) == 0
    assert sp.simplify(b.trace() - (1-sp.sqrt(5))/2) == 0
    seed, shots = 4293383407, 16384
    rng = np.random.default_rng(seed)
    observations = []
    for power in (0,1,2):
        weak_output = b**power
        spatial_output = a**power
        fixed_upper = sp.simplify((1-weak_output[2,2])/2)
        spinor_upper = sp.simplify((1-spatial_output[2,2])/2)
        # The co-rotated detector has both unitary and inverse explicitly
        # applied: its axis is R z. At the same output a fixed detector reads z.
        z = sp.Matrix([0,0,1])
        rotated_upper = sp.simplify((1-(weak_output*z).dot(weak_output*z))/2)
        assert rotated_upper == 0
        rotated_idle = sp.simplify((1-z.dot(weak_output*z))/2)
        assert rotated_idle == fixed_upper
        overt = np.linalg.matrix_power(u, power) @ down
        assert abs(abs(overt[0])**2 - float(fixed_upper)) < 5e-13
        counts = int(rng.binomial(shots, float(fixed_upper)))
        observations.append({'repeated_vertex_turns': power, 'conditioned_lower_inputs_per_bank': shots,
                             'fixed_receiver_upper_exact': str(fixed_upper), 'fixed_receiver_upper_hits': counts,
                             'co_rotated_upper_exact': str(rotated_upper), 'co_rotated_upper_hits': 0,
                             'co_rotated_detector_on_idle_stock_upper_hits': int(rng.binomial(shots, float(rotated_idle))),
                             'spatial_spin_half_z_analyzer_upper_comparator': str(spinor_upper)})
    def from_two(rotation):
        return sp.simplify((1-(rotation**2)[2,2])/(1-rotation[2,2]))
    weak_ratio = from_two(b)
    spatial_ratio = from_two(a)
    assert sp.simplify(weak_ratio - (3-sp.sqrt(5))/2) == 0
    assert sp.simplify(spatial_ratio - (3+sp.sqrt(5))/2) == 0
    bounds = sqrt(log(4/0.01)/(2*shots))
    p1,p2 = [row['fixed_receiver_upper_hits']/shots for row in observations[1:]]
    ratio_bounds = [(p2-bounds)/(p1+bounds), (p2+bounds)/(p1-bounds)]
    assert ratio_bounds[0] < float(weak_ratio) < ratio_bounds[1] < float(spatial_ratio)
    return {'law': 'Reciprocal Seam v3', 'fixture': chamber['fixture'], 'receiver': chamber['receiver'],
            'registered_source_partner_receiver': named, 'original_chart': identity['properties']['chart'],
            'original_trial': terminal, 'conditioning': identity['properties']['fresh_charge_and_colour_preparation'],
            'inputs_sha256': {'identity.json':identity_sha, 'chamber.json':chamber_sha,
                              'atomic-rechart.json':certificate_sha},
            'frame_definition': 'Ordinary material directions in the 5−√5 cell Laplacian sector. The declared weak lifts rotate its algebraic conjugate 5+√5 sector.',
            'registered_chart_actions': len(records), 'registered_signed_lifts': 2*len(records),
            'proper_maps_preserving_fixed_lower_charge': len(fixed),
            'signed_lifts_preserving_fixed_lower_charge': 2*len(fixed),
            'fixed_lower_probability_counts_over_proper_maps': dict(sorted(charge_hist.items())),
            'opposite_order_test': {'material_axes': ['x','y'], 'native_words_x': xwords, 'native_words_y': ywords,
                                    'material_chart_commutator': '+I', 'weak_code_commutator': '-I',
                                    'ordered_fringe_reference': 'XY versus YX with no intermediate charge measurement.',
                                    'fixed_charge_before_each_arm': -1, 'fixed_charge_after_first_pulse_word': 0,
                                    'fixed_charge_after_second_pulse_word': -1, 'exact_bright_probability': 0,
                                    'material_port_permutation_only_bright_probability': 1},
            'vertex_port': 2, 'two_pulse_ports': certificate['two_pulse_vertex_generators'][2],
            'material_angle_degrees_per_turn': 72, 'weak_analyzer_angle_degrees_per_turn': 144,
            'lift_words': words, 'seed': seed, 'observations': observations,
            'weak_flip_ratio_2_to_1_exact': str(weak_ratio),
            'spatial_spin_half_flip_ratio_2_to_1_exact': str(spatial_ratio),
            'fixed_analyzer_simulated_ratio': p2/p1, 'ratio_interval_joint_99': ratio_bounds,
            'scope': 'Additional receiver tests on matched conditional stock replicas. The spatial comparator is a spin analyzer in the ordinary material frame. Interpreting that frame as decoded bulk space requires its own premise. The ordinary fixed charge and the co-rotated detector are separately named.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--verify', action='store_true')
    mode.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = json.dumps(read(), indent=2) + '\n'
    receipt = HERE / 'weak-lift.json'
    if args.write:
        receipt.write_text(result)
    else:
        assert result == receipt.read_text()
    print(f'{"Wrote" if args.write else "Verified"} the 60 chart actions and same-tag charge rotation experiment.')
