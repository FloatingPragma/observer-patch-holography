"""Measure reflected two-end colour returns on independently or jointly supplied native sign stocks."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from collections import deque

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier

HERE = Path(__file__).resolve().parent
SHOTS = 2**25
SEEDS = (221117, 221151)
TIMES = (0, 1, 2, 4, 8, 16)
DISTANCES = (1, 3, 14, 32, 64)
I = np.eye(3)
II = np.eye(9)
SWAP = II.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
S = I.ravel()/math.sqrt(3)
C = np.roll(I, 1, axis=0).ravel()/math.sqrt(3)
SOURCES = {'trace': S, 'cyclic': C,
           'coherent': (S+1j*C)/math.sqrt(2),
           'axial_pair': np.kron(I[2], I[2])}


def stationary_addresses():
    """Choose the first addressed stop at each requested graph distance by BFS."""
    stations = []
    for depth, board in zip(DISTANCES, (carrier.cell(), carrier.cell(),
                                         *(carrier.federation(i) for i in range(3)))):
        distance = {0: 0}
        queue = deque([0])
        while queue:
            a = queue.popleft()
            for b in board.neighbours[a]:
                if b not in distance:
                    distance[b] = distance[a]+1
                    queue.append(b)
        end = min(i for i, hops in distance.items() if hops == depth)
        stations.append({'cells': board.cells, 'endpoints': [0,end], 'hops':depth})
    return stations


def matrices():
    """Use both orders of all 30 actual six-level seams, checked on both triplets."""
    vectors, _ = law.port_vectors()
    antipode = [int(np.argmin(np.linalg.norm(vectors+v, axis=1))) for v in vectors]
    menus = {}
    for x, y in law.LABELLING:
        for edge in ((x, y), (y, x)):
            unitary = sum(law.seam_kraus(edge, math.sqrt(2)))
            np.testing.assert_allclose(unitary.T @ unitary, np.eye(6), atol=2e-14)
            assert np.linalg.norm(unitary.imag) < 2e-14
            menus[edge] = unitary.real
    for (i, j), turn in menus.items():
        np.testing.assert_allclose(menus[antipode[j], antipode[i]], turn.T, atol=2e-14)
    return [u[:3, :3] for u in menus.values()]


def activation(eta):
    """Three independently supplied SWAP tests at each end. A visit mixes entire stock sets."""
    cuts = [(II+SWAP)/2, (II-SWAP)/2]
    two_bells = np.einsum('ij,kl->ikjl', I, I).reshape(9, 9)/3
    bell = np.asarray([[np.linalg.norm(a @ two_bells @ b.T)**2 for b in cuts] for a in cuts])
    marginal = np.asarray([np.trace(a)/9 for a in cuts])
    single = [np.outer(marginal, marginal), bell]
    flags = np.zeros((2, 2))
    for weight, pair_signs in zip([1-eta, eta], single):
        for a, b in itertools.product(itertools.product(range(2), repeat=3), repeat=2):
            active_a = int(a[2] and not (a[0] and a[1]))
            active_b = int(b[2] and not (b[0] and b[1]))
            flags[active_a, active_b] += weight*math.prod(pair_signs[s, t] for s, t in zip(a,b))
    return flags


def acquire(rng, values):
    probabilities = np.asarray(values, dtype=float)
    assert abs(sum(probabilities)-1) < 1e-11
    return rng.multinomial(SHOTS, probabilities.clip(0)/probabilities.clip(0).sum()).tolist()


def main(filled_gate=False):
    turns = matrices()
    single = sum(turns)/len(turns)
    r = float(np.trace(single)/3)
    np.testing.assert_allclose(single, r*I, atol=2e-14)
    projected = [np.outer(S,S), (II-SWAP)/2, (II+SWAP)/2-np.outer(S,S)]
    multiplets = [int(round(np.trace(q))) for q in projected]
    both = sum(np.kron(u,u) for u in turns)/len(turns)
    characters = [float(np.trace(q @ both)/m) for q, m in zip(projected, multiplets)]
    np.testing.assert_allclose(both, sum(c*q for c,q in zip(characters,projected)), atol=2e-14)
    p = 8/27
    single_pulse = 1-p+p*r
    # A freshly supplied native sign stock and an independent ordered cartridge
    # act on the first delivered material port of an occupied spatial link.
    link_clock = np.kron((1-p)*I+p*single, I)
    records = {}
    labs = {str(s): {} for s in SEEDS}
    rngs = [np.random.default_rng(s) for s in SEEDS]
    for key, eta in [('independent', 0), ('mixed', .5), ('paired', 1)]:
        flags = activation(eta)
        np.testing.assert_allclose([sum(flags[1,:]), sum(flags[:,1])], [p,p], atol=2e-14)
        kernel = sum(sum(flags[i,j]*np.kron(u if i else I,u if j else I)
                         for i,j in itertools.product(range(2),repeat=2)) for u in turns)/len(turns)
        assert np.min(np.linalg.eigvalsh(kernel))>0
        levels = [float(np.trace(q @ kernel)/m) for q,m in zip(projected,multiplets)]
        np.testing.assert_allclose(kernel, sum(x*q for x,q in zip(levels, projected)), atol=4e-14)
        assert max(levels) <= 1+2e-14
        if filled_gate and key == 'independent':
            changed = np.linalg.matrix_power(link_clock,3) @ kernel
            value = float(S @ np.linalg.matrix_power(changed,4) @ S)
            if abs(value-levels[0]**4)>.01:
                raise ValueError('three serviced spatial slots change the held four-visit pair return')
        spectra = {name:[float(np.vdot(src, np.linalg.matrix_power(kernel,t) @ src).real)
                         for t in TIMES] for name,src in SOURCES.items()}
        records[key] = {'flags': flags.tolist(), 'eigenvalues': levels, 'spectra': spectra}
        for seed, rng in zip(SEEDS, rngs):
            lab = {'flags_00_01_10_11': acquire(rng, flags.ravel()), 'stopped': {}}
            for distance in DISTANCES:
                settings = {}
                for name, values in spectra.items():
                    # Each table is a distinct cohort of initial preparations.
                    for t, v in zip(TIMES, values):
                        settings[f'{name}_{t}'] = acquire(rng, [(1+v)/2,(1-v)/2])
                lab['stopped'][str(distance)] = settings
            if eta == 0:
                lab['calibration_one_fresh_material_clock'] = acquire(rng, [(1+single_pulse)/2,(1-single_pulse)/2])
                lab['filled_route_one_extra_clock_per_hop_and_visit'] = {}
                for hops in (1,2,3):
                    changed = np.linalg.matrix_power(link_clock,hops) @ kernel
                    v = float(S @ np.linalg.matrix_power(changed,4) @ S)
                    lab['filled_route_one_extra_clock_per_hop_and_visit'][str(hops)] = acquire(rng, [(1+v)/2,(1-v)/2])
            labs[str(seed)][key] = lab
    return {'candidate_sha256': hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
            'shots': SHOTS, 'times': TIMES, 'graph_hops': DISTANCES, 'stationary_addresses': stationary_addresses(), 'characters': characters,
            'multiplicities': multiplets, 'one_end_amplitude': single_pulse, 'fields': records,
            'simulated_observers': labs}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emit', action='store_true')
    parser.add_argument('--mutate', action='store_true', help='service three real spatial slots during every holding visit')
    args = parser.parse_args()
    try:
        rendered = json.dumps(main(args.mutate), indent=2)+'\n'
    except ValueError as error:
        raise SystemExit('FAIL: '+str(error))
    if args.emit:
        print(rendered,end='')
    elif rendered != (HERE/'RECORDS.json').read_text():
        raise SystemExit('FAIL: native colour or count records changed')
    else:
        print('The ordered native turns, recorded SWAP controls and reflected colour returns reproduce.')
