"""Exact address-reference and external-probe laws on a registered v3 contact history.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from .. import exact_release, free_meter
from ..quiet_swap_meter import swap_order

HERE = Path(__file__).resolve().parent
BIRTH = (101, 266)
CODE = [i for i, load in enumerate(LOADS) if load == 1]
WEAK = [WEAK_UP, WEAK_DOWN]
D = len(CODE)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def bell_returns(kraus):
    """Born weights of the two local Bell projectors, normalized Choi input."""
    ident = sp.eye(D**2)
    require(sum((k.H * k for k in kraus), sp.zeros(D**2)) == ident, 'Incomplete channel')
    first = second = both = 0
    for k in kraus:
        # One Bell projection contracts equal output and input indices of that site.
        left = sp.Matrix(D, D, lambda j, l: sum(k[i*D+j, i*D+l] for i in range(D)))
        right = sp.Matrix(D, D, lambda i, j: sum(k[i*D+l, j*D+l] for l in range(D)))
        first += (left.H * left).trace() / D**3
        second += (right.H * right).trace() / D**3
        both += abs(k.trace())**2 / D**4
    values = [both, first-both, second-both, 1-first-second+both]
    require(sum(values) == 1 and min(values) >= 0, 'Invalid return weights')
    return list(map(str, values))


def quiet_maps():
    columns = [charged_write(a, b) for a, b in product(CODE, repeat=2)]
    quiet = sorted({label for column in columns for label in column if abs(label[1]) < 2})
    written = sp.Matrix([[column.get(label, 0) for column in columns] for label in quiet])
    restored = written.H * written
    swapped = sp.eye(D**2)[:, [b*D+a for a, b in product(range(D), repeat=2)]]
    weak = sp.diag(*(int(i in WEAK) for i in CODE))
    blocks = [weak, sp.eye(D)-weak]
    # Recording the two local block labels and then forgetting them.
    pinched = [sp.kronecker_product(a, b) * restored for a, b in product(blocks, repeat=2)]
    return {'native': [restored], 'exchange': [swapped * restored], 'block_read': pinched}


def strict_density(load_a, load_b):
    basis = {0: VACANT, 2: DOUBLE}
    blocks = {}
    for (coin, contrast, x, y), amp in charged_write(basis[load_a], basis[load_b]).items():
        vec = blocks.setdefault((coin, contrast), sp.zeros(4, 1))
        vec[2*WEAK.index(x)+WEAK.index(y)] += amp
    return sum((v * v.H for v in blocks.values()), sp.zeros(4))


def sign_effects():
    # exact_release verifies that all registered effects have exactly these
    # representable dyadic components. Convert the binary values losslessly.
    def as_exact(z):
        return sp.Rational(float(z.real)) + sp.I * sp.Rational(float(z.imag))
    return {axis: [sp.Matrix(m).applyfunc(lambda x: as_exact(complex(x))) for m in meters]
            for axis, meters in zip('XYZ', free_meter.effects(), strict=True)}


def one_site_law(origin, births, loads, effects):
    # Every strict pair has weak marginal I/2; each held one-load has code marginal I/5.
    if any(origin in pair for pair in births):
        basis = WEAK
    else:
        basis = [i for i, load in enumerate(LOADS) if load == int(loads[origin])]
    return [sum(e[i, i] for i in basis) / len(basis) for e in effects]


def read(origins, births, loads, effects, singlet, switched):
    if tuple(sorted(origins)) in births:
        # These two preparations and their sign laws are exchange symmetric.
        source = switched if tuple(sorted(origins)) == BIRTH else singlet
        small = [effect.extract(WEAK, WEAK) for effect in effects]
        weights = [(source * sp.kronecker_product(x, y)).trace() for x, y in product(small, repeat=2)]
    else:
        a, b = [one_site_law(i, births, loads, effects) for i in origins]
        weights = [x*y for x, y in product(a, b)]
    require(sum(weights) == 1 and min(weights) >= 0, 'Incomplete signed meter')
    return list(map(str, weights))


def history():
    manifest = json.loads((free_meter.RUNS / 'manifest.json').read_text())
    spec = next(r for r in manifest['runs'] if r['level'] == 2)
    archive = free_meter.RUNS / spec['archive']
    digest = sha256(archive.read_bytes()).hexdigest()
    require(digest == spec['archive_sha256'], 'Unverified Level 2 archive')
    loads, pairs, _ = free_meter.release(free_meter.RUNS, spec)
    births = {(int(a), int(b)) for a, b, _, _ in pairs}
    with np.load(archive, allow_pickle=False) as records:
        rows, graph = records['primary_rows'], records['neighbors']
    order, swaps = swap_order(rows, graph)
    depths = rows[:, 8:14].copy().view('<u2')
    quiet = []
    for a in range(len(graph)):
        for slot, neighbor in enumerate(graph[a]):
            b = int(neighbor)
            depth = int(depths[a, slot])
            if a < b and depth and rows[a, 4+slot] == 5:
                if all(not any(0 < t < depth for t in depths[site]) for site in (a, b)):
                    quiet.append((depth, a, b))
    depth, a, b = min(quiet)
    birth_records = []
    for u in BIRTH:
        for slot, neighbor in enumerate(graph[u]):
            byte = int(rows[u, 4+slot])
            birth_records.append({'station': u, 'peer': int(neighbor), 'local_booking_depth': int(depths[u, slot]),
                                  'self_load': byte & 3, 'peer_load': (byte >> 2) & 3, 'kind': byte >> 4})
    source = next(r for r in birth_records if r['station'] == BIRTH[0] and r['peer'] == BIRTH[1])
    require(source['kind'] == 1 and BIRTH in births, 'Named pair did not form')
    require(sum(r['local_booking_depth'] > source['local_booking_depth'] for r in birth_records) == 4,
            'Named pair lost the four further contacts')
    return {'archive_sha256': digest, 'seed': spec['seed'], 'reference_witness': [a, b],
            'reference_witness_depth': depth, 'first_service_eligible_pairs': len(quiet),
            'named_birth_and_contacts': birth_records, 'equal_single_swaps': swaps}, source, loads, births, order


def run():
    exact_release.verify()
    witness, source, loads, births, order = history()
    reference = {arm: bell_returns(maps) for arm, maps in quiet_maps().items()}
    require(reference['native'] == ['1', '0', '0', '0'] and
            reference['exchange'] == ['1/25', '0', '0', '24/25'] and
            reference['block_read'] == ['169/625', '156/625', '156/625', '144/625'],
            'Unexpected address-return experiment')
    singlet = strict_density(source['self_load'], source['peer_load'])
    meters = sign_effects()
    z = [sp.kronecker_product(p.extract(WEAK, WEAK), sp.eye(2)) for p in meters['Z']]
    dephased = sum((k * singlet * k.H for k in z), sp.zeros(4))
    destinations = tuple(sorted(int(np.where(order == site)[0][0]) for site in BIRTH))
    require(not set(destinations).intersection(BIRTH), 'External sensitivity control needs two outside recipients')
    panels = {}
    for arm, origins in [('native', np.arange(len(order))), ('exchange', order)]:
        for label, addresses in [('birth', BIRTH), ('exterior', destinations)]:
            station_origins = tuple(int(origins[v]) for v in addresses)
            data = {}
            for preparation, rho in [('intact', singlet), ('Z_read_at_birth', dephased)]:
                data[preparation] = {
                    axis: read(station_origins, births, loads, effects, singlet, rho)
                    for axis, effects in meters.items()
                }
            data['addresses'] = list(addresses)
            panels[f'{arm}_{label}'] = data

    def difference(panel, axis):
        return sum(abs(sp.Rational(a)-sp.Rational(b)) for a, b in zip(
            panel['intact'][axis], panel['Z_read_at_birth'][axis], strict=True)) / 2
    distances = {name: {axis: str(difference(panel, axis)) for axis in meters}
                 for name, panel in panels.items()}
    blind = dict.fromkeys('XYZ', '0')
    sensitive = {'X': '1/2', 'Y': '1/2', 'Z': '0'}
    require(list(distances.values()) == [sensitive, blind, blind, sensitive],
            'Matched outside-signal control differs')
    return {'law': 'Reciprocal Seam v3, 20261201-versioned-v3, ordinary primary cut',
            'acquisition': 'exact Born probabilities of added meters on fixed sharp receipts',
            'history': witness, 'joint_bell_order': ['both pass', 'only first passes', 'only second passes', 'both fail'],
            'reference_return': reference, 'signs_in_row_and_column_order': ['minus', 'outside weak', 'plus'],
            'signed_joint_laws_row_major': panels, 'intact_vs_Z_read_total_variation': distances}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify', action='store_true')
    result = run()
    if cli.parse_args().verify:
        require(result == json.loads((HERE/'results.json').read_text()), 'Saved receipt differs')
        print('Verified the full five-level returns and all native and exchange sign panels.')
    else:
        print(json.dumps(result, indent=2))
