"""Read the stationary phase of the received Level 202 stock against a parked port."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[7]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data, science_module
import sys

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent

SEED = 2026120217
SHOTS = 2**18  # independent banks of already received, re-prepared stocks
EXPOSURES = (0., 1/8, 3/16)


def profile(cycle, desired):
    """Native rotation pulses and port phases whose first column is the requested mode."""
    order = np.asarray(cycle)
    magnitudes = np.abs(desired[order])
    np.testing.assert_allclose(np.linalg.norm(magnitudes), 1, atol=2e-13)
    gates = []
    for index in range(len(order) - 1):
        remaining = np.linalg.norm(magnitudes[index:])
        if remaining == 0:
            break
        gates.append((order[index], order[index+1], magnitudes[index]/remaining,
                      -np.linalg.norm(magnitudes[index+1:])/remaining))
    return gates, np.exp(1j*np.angle(desired))


def prepare(cycle, mode):
    vacancy_selector = science_module("birth_vacancy_recoil").vacancy_selector
    gates, phases = profile(cycle, mode)
    stock = phases * vacancy_selector(np.eye(12)[cycle[0]], gates)
    np.testing.assert_allclose(stock, mode, atol=2e-13)
    return stock


def detector(cycle, mode, stock):
    vacancy_selector = science_module("birth_vacancy_recoil").vacancy_selector
    gates, phases = profile(cycle, mode)
    combined = vacancy_selector(phases.conj()*stock, gates, inverse=True)
    amplitude = combined[cycle[0]]
    np.testing.assert_allclose(amplitude, np.vdot(mode, stock), atol=2e-13)
    return float(np.clip(abs(amplitude)**2, 0., 1.))


def ramsey(cycle, h, ref, active, gap, rng, radius):
    plus = (ref + active)/np.sqrt(2)
    plus_y = (ref - 1j*active)/np.sqrt(2)
    stock = prepare(cycle, plus)
    np.testing.assert_allclose(np.vdot(ref, active), 0, atol=2e-13)
    base = np.vdot(ref, h @ ref).real
    np.testing.assert_allclose(h @ ref, base*ref, atol=2e-13)
    np.testing.assert_allclose(h @ active, (base+gap)*active, atol=2e-13)
    panels = []
    lower, upper = -np.inf, np.inf
    for duration in EXPOSURES:
        free = expm(-1j*duration*h) @ stock
        probabilities = np.array([detector(cycle, analyzer, free) for analyzer in (plus, plus_y)])
        predicted = (1+np.array([np.cos(gap*duration), np.sin(gap*duration)]))/2
        np.testing.assert_allclose(probabilities, predicted, atol=2e-13)
        # A hypothetical common one-stock scalar changes the phase on both paths.
        # The earlier literal occupied/empty work survey has a different reference.
        changed = expm(-1j*duration*(h + 3*np.eye(12))) @ stock
        np.testing.assert_allclose([detector(cycle, v, changed) for v in (plus, plus_y)],
                                   probabilities, atol=2e-13)
        counts = rng.binomial(SHOTS, probabilities)
        observed = 2*counts/SHOTS - 1
        phase = np.arctan2(observed[1], observed[0])
        phase_radius = np.arcsin(2*np.sqrt(2)*radius/np.linalg.norm(observed))
        row = {'exposure': duration, 'yes_XY': counts.tolist()}
        if duration:
            # On the declared generator branch there is no wrap at these exposures.
            assert -np.pi < phase-phase_radius < phase+phase_radius < np.pi
            lower = max(lower, (phase-phase_radius)/duration)
            upper = min(upper, (phase+phase_radius)/duration)
        panels.append(row)
    assert lower <= gap <= upper
    return {'panels': panels, 'rate_interval_per_exposure': [float(lower), float(upper)],
            'exact_rate_per_exposure': gap}


def run():
    KAPPA = science_module("birth_vacancy_recoil").KAPPA
    local_generator = science_module("birth_vacancy_recoil").local_generator
    files = ['birth-vacancy-recoil.json','birth-zero-exchange.json','compact-cells.json']
    raw = [(archive_data() / f).read_bytes() for f in files]
    transfer, birth, geometry = map(json.loads, raw)
    digests = {f: sha256(data).hexdigest() for f, data in zip(files, raw)}
    assert birth['fixture'] == transfer['fixture'] == 4293383343
    assert transfer['release_geometry_sha256'] == birth['geometry_sha256'] == digests[files[2]]
    custody = transfer['custody']
    assert custody['path'][0] == transfer['receiver_port'] == birth['pulse_and_pointer']
    assert custody['path'][-1] == [custody['outside_station'], custody['entry_port']]
    cycle = custody['cycle']
    ref_port = custody['entry_port']
    assert cycle[0] == ref_port and sorted(cycle) == list(range(12))
    edges = {tuple(sorted(ab)) for ab in geometry['internal']}
    assert all(tuple(sorted(pair)) in edges for pair in zip(cycle, cycle[1:]+cycle[:1]))
    face = next(face for face in combinations(sorted(set(cycle)-{ref_port}), 3)
                if all(pair in edges for pair in combinations(face, 2)))
    ref = np.eye(12)[ref_port]
    rng = np.random.default_rng(SEED)
    radius = np.sqrt(np.log(2*len(EXPOSURES)*2*3/0.01)/(2*SHOTS))
    readings = {}
    for name, ports in [('active_bond', face[:2]), ('active_triangle', face)]:
        h = local_generator(combinations(ports, 2))
        active = np.zeros(12)
        active[list(ports)] = 1/np.sqrt(len(ports))
        gap = KAPPA*(len(ports)-1)
        readings[name] = ramsey(cycle, h, ref, active, gap, rng, radius)
        readings[name]['active_ports'] = list(ports)
    # The usual two-mode cell hand on a separate bank has an independent phase gap.
    h = local_generator(sorted(edges))
    energies, eigenvectors = np.linalg.eigh(h)
    hand_gap = (5-np.sqrt(5))/2
    reference = np.ones(12)/np.sqrt(12)
    manifold = eigenvectors[:, np.isclose(energies, 5*KAPPA+hand_gap, atol=1e-12,rtol=0)]
    assert manifold.shape == (12,3)
    mode = manifold @ (manifold.T @ ref)
    mode /= np.linalg.norm(mode)
    hand = ramsey(cycle, h, reference, mode, hand_gap, rng, radius)
    cmin, cmax = hand['rate_interval_per_exposure']
    assert cmin > 0
    for result in readings.values():
        low, high = result['rate_interval_per_exposure']
        result['phase_rate_per_hand_rate_interval'] = [low/cmax, high/cmin]
        result['exact_phase_rate_per_hand_rate'] = result['exact_rate_per_exposure']/hand_gap
    assert readings['active_bond']['phase_rate_per_hand_rate_interval'][1] < readings['active_triangle']['phase_rate_per_hand_rate_interval'][0]
    return {'fixture': birth['fixture'], 'receiver': transfer['receiver_port'],
            'chamber': custody['outside_station'], 'parked_port': ref_port, 'input_sha256': digests,
            'preparation': 'Simulated matched copies conditional on custody of the original received stock. The opening mask, splitters, phased analyzers and independently prepared full-cell hand are experimental controls.',
            'shots_per_terminal_quadrature': SHOTS, 'seed': SEED, 'probability_halfwidth': radius,
            'coverage': '99% simultaneous Hoeffding across 18 independently sampled click banks on the declared phase branch.',
            'stock_clock': readings, 'calibrating_hand': hand,
            'interpretation': 'The beat against a parked stock changes with active contacts. A common one-stock energy cancels in this equal-exposure interferometer. A change to a total energy per stock would change the earlier occupied versus literal empty total-energy prediction. The earlier work instrument measures the declared seam generator. The experiment supplies no unequal proper-time reading or ambient vacuum-referred frequency of the original free defect in a decoded bulk frame.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = run()
    path = HERE/'energy.json'
    if args.verify:
        assert result == json.loads(path.read_text()), 'Stored Ramsey readings differ'
    else:
        path.write_text(json.dumps(result, indent=2)+'\n')
    print(('Verified ' if args.verify else 'Wrote ')+str(path))
