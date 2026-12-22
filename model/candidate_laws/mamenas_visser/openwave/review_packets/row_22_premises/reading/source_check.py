"""Bind the reduced heat and address instrument to native six-level matrices."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from model.executable_model.symmetry import rotations
from model.experiments.mamenas_visser_formation.reference import operators
from ...row_09.native_energy_transfer.__main__ import references
from ..colour_clock import farthest_path


HERE = Path(__file__).resolve().parent
CALIBRATION = HERE.parents[1] / 'row_09/native_energy_transfer/results.json'


def published_inputs():
    calibration = json.loads(CALIBRATION.read_text())
    paths = {}
    for board in (carrier.cell(), *(carrier.federation(i) for i in range(3))):
        path = farthest_path(board)
        assert all(b in board.neighbours[a] for a, b in zip(path, path[1:]))
        paths[str(board.cells)] = path
    return {
        'source_sha256': hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
        'calibration_sha256': hashlib.sha256(CALIBRATION.read_bytes()).hexdigest(),
        'theta': law.THETA,
        'host_vectors': law.port_vectors()[0].tolist(),
        'paths_including_two_initial_colour_addresses': paths,
        'reference_gap_radians': calibration['summary']['0']['native_clock_gap'],
        'reference_gap_99_intervals': [lab['gap_calibrations'][0]['positive_gap_interval_99']
                                       for lab in calibration['labs']],
    }


def audit_actual_instrument(inputs):
    # A three-component off-board partner and two actual six-level stocks.
    # Mark the first stock in a Bell pair with the partner. Every retained
    # word still permits this arbitrary entanglement and both output addresses.
    (frame, levels), _ = references()[0]
    coords = np.array(inputs['host_vectors'])
    edge_labels = {(a % 12, b % 12) for route in inputs['paths_including_two_initial_colour_addresses'].values()
                   for a, b in zip(route[1:], route[2:])}
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    error = 0.0
    # The complete orbit of the reference axis determines the second and fourth
    # angular moments used for all three terminal level probabilities.
    axes = []
    for permutation in rotations():
        u, v = coords[[permutation[0], permutation[1]]]
        axis = (u+v)/4 + math.sqrt(2)*np.cross(u, v)/8
        axes.append(axis/np.linalg.norm(axis))
    axes = np.array(axes)
    for a, b in edge_labels:
        for sign in (1, -1):
            vals = operators(a, b, int(sign == -1))
            w = sum(vals)
            p = (eye + sign * swap) / 2
            # Resolve both sectors and both retained daughter stocks explicitly.
            for pos in (0, 1):
                mark = [np.eye(6)[:, 3+k] for k in range(3)]
                host = frame[:, 0]
                source = np.stack([np.kron(m, host) if pos == 0 else np.kron(host, m)
                                   for m in mark], axis=1) / math.sqrt(3)
                for moved in (False, True):
                    final_pos = pos ^ moved
                    pair_op = np.kron(vals[1-final_pos], vals[final_pos])
                    observed = pair_op @ p @ source
                    expected = np.stack([np.kron(w @ m, w @ host) if final_pos == 0
                                         else np.kron(w @ host, w @ m) for m in mark], axis=1)
                    expected *= (sign if moved else 1) / (2 * math.sqrt(3))
                    error = max(error, float(np.max(abs(observed - expected))))
            active = math.sqrt(2) if sign == -1 else 0.0
            u, v = coords[[a, b]]
            rotvec = -law.THETA * (active*(u+v)/4 + active**2*np.cross(u, v)/8)
            error = max(error, float(np.max(abs(Rotation.from_rotvec(rotvec).as_matrix() - w[:3, :3]))))
            if np.linalg.norm(rotvec) > 1e-11:
                projection = axes @ (rotvec/np.linalg.norm(rotvec))
                error = max(error, abs(np.mean(projection**2)-1/3), abs(np.mean(projection**4)-1/5))
    # Independently check a returned polarized donor against the commissioned
    # cold receiver for all signs and 36 local level pairs on all reached seams.
    refops = {s: law.pair_kraus(law.seam_kraus((0, 1), 0 if s == 1 else math.sqrt(2))) for s in (1, -1)}
    for a, b in edge_labels:
        u = sum(operators(a, b, 1))
        donor = u @ frame[:, 0]
        joint = np.kron(donor, frame[:, 0])
        weights = abs(frame.conj().T @ donor)**2
        for sign in (1, -1):
            projected = (eye + sign*swap) @ joint / 2
            true = np.zeros((3, 3))
            for op in refops[sign]:
                true += abs(np.kron(frame, frame).conj().T @ (op @ projected)).reshape(3, 3)**2
            forecast = np.zeros((3, 3))
            if sign == 1:
                forecast[0, 0] = weights[0]
            for i in (1, 2):
                forecast[0, i] = forecast[i, 0] = weights[i] / 4
            error = max(error, float(np.max(abs(true - forecast))))
    assert error < 2e-12 and abs(levels[1]-inputs['reference_gap_radians']) < 1e-11
    return len(edge_labels), error


def audit_colour_feedback():
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    (frame, _), _ = references()[0]
    warm = (np.outer(frame[:, 0], frame[:, 0].conj()) + law.SECTORS[0]/3)/2
    projector = lambda v: np.outer(v, v.conj())
    probabilities = {}
    for label, shift, dephased in (('trace', 0, False), ('cyclic', 1, False), ('cyclic_dephased', 1, True)):
        words = [np.kron(np.eye(6)[3+i], np.eye(6)[3+(i+shift) % 3]) for i in range(3)]
        pair = sum(projector(v) for v in words)/3 if dephased else projector(sum(words))/3
        active_weights = []
        for source_sign in (1, -1):
            p = (eye + source_sign*swap)/2
            for setting in ([0.0] if source_sign == 1 else [0.0, math.sqrt(2)]):
                k = law.pair_kraus(law.seam_kraus((0, 1), setting))
                post = law.channel(k, p @ pair @ p)
                weight = np.trace(post).real
                if weight < 1e-14:
                    continue
                moving = np.trace(post.reshape(6, 6, 6, 6), axis1=0, axis2=2)/weight
                def minus(r, s):
                    return law.probability(np.kron(r, s), (eye-swap)/2)
                a = minus(moving, moving)
                b = minus(warm, warm)
                cross = minus(moving, warm)
                actual = 0
                for aa, pa in ((-1, a), (1, 1-a)):
                    for bb, pb in ((-1, b), (1, 1-b)):
                        for ab, pc in ((-1, cross), (1, 1-cross)):
                            setting = math.sqrt(np.clip(aa+bb-2*ab, 0, 2))
                            actual += pa*pb*pc*(setting > 0)
                active_weights.append(actual)
        reference = 15/32 if label == 'cyclic' else 11/24
        assert max(abs(x-reference) for x in active_weights) < 1e-12
        probabilities[label] = reference
    return probabilities


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emit', action='store_true')
    args = parser.parse_args()
    inputs = published_inputs()
    if args.emit:
        print(json.dumps(inputs, indent=2))
    else:
        assert inputs == json.loads((HERE/'INPUT.json').read_text())
        cases, error = audit_actual_instrument(inputs)
        print(f'{cases} ordered native port-label pairs, both signs and both motion outcomes; maximum error {error:.3g}')
        print('Native colour collision and all three feedback signs:', audit_colour_feedback())
