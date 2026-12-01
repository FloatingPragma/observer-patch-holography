"""Passive port arrivals under the original summed generator and a single half-turn gateway twist."""
from math import factorial

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from . import law
from .gateway_meter import check
from .gateway_release_bound import certificate


def _norm_polynomial(paths):
    """|sum n_k z^k|² in Z[z]/Phi_20, z a primitive twentieth root."""
    coefficients = [0] * 20
    for k, count in paths.items():
        for j, other in paths.items():
            coefficients[(k-j) % 20] += count*other
    # Phi_20(z) = z^8 - z^6 + z^4 - z^2 + 1.
    for k in range(19, 7, -1):
        lead = coefficients[k]
        for offset, factor in ((0, -1), (2, 1), (4, -1), (6, 1)):
            coefficients[k-8+offset] += lead*factor
    return coefficients[:8]


def first_arrival(car, start, gate):
    """Count all shortest paths by phase, for the published and twisted −3 links."""
    frontier = {start: ({0: 1}, {0: 1})}
    seen = {start}
    for distance in range(1, car.n):
        following = {}
        for u, pair in frontier.items():
            for v in car.neighbours[u]:
                if v in seen:
                    continue
                nxt = following.setdefault(v, ({}, {}))
                native = law.seam_units(law.B, u, v)
                half = 10 if (min(u,v), max(u,v)) == gate else 0
                for counts, dest, shift in zip(pair, nxt, (native, native+half), strict=True):
                    for phase, count in counts.items():
                        k = (phase + shift) % 20
                        dest[k] = dest.get(k, 0) + count
        if not following:
            break
        for v in sorted(following):
            left, right = following[v]
            diff = [a-b for a, b in zip(_norm_polynomial(left), _norm_polynomial(right), strict=True)]
            if any(diff):
                return {'port': v, 'seam_distance': distance, 'shortest_paths': sum(left.values()),
                        'power_of_exposure': 2*distance, 'coefficient_in_z': diff,
                        'denominator': (2**distance * factorial(distance))**2}
        seen.update(following)
        frontier = following
    raise ArithmeticError('no shortest-path arrival distinguishes the two laws')


def _generators(car, species, gate):
    base = law.one_load_generator(car, species)
    a, b = gate
    original = law.seam(species, a, b)
    changed = law.seam_at(original.units + 10*species.load, species.rule, species.kappa)
    difference = changed.reduced() - original.reduced()
    indices = [original.loads.index(pair) for pair in ((1, 0), (0, 1))]
    local = difference[np.ix_(indices, indices)]
    delta = sparse.coo_matrix((local.ravel(), ([a,a,b,b], [a,b,a,b])), shape=base.shape).tocsr()
    delta.eliminate_zeros()
    if delta.nnz != (0 if species == law.A else 2):
        raise ArithmeticError('twist changed the wrong one-load generator entries')
    return base, base + delta


def releases(loops):
    walk = loops.walks[0]
    start = walk[0]
    gate = tuple(sorted(walk[:2]))
    witness = first_arrival(loops.car, start, gate)
    port, d = witness['port'], witness['seam_distance']
    prep = np.zeros(loops.car.n)
    prep[start] = 1
    records = {}
    for species in law.FRAMED:
        pair = _generators(loops.car, species, gate)
        leading, readings = [], []
        for h in pair:
            # Remove the common agreement energy. Diagonal terms cannot reach a port at distance d in d steps.
            h = h - 6*species.kappa*sparse.eye(loops.car.n)
            step = prep
            for _ in range(d):
                step = h @ step
            leading.append(abs(step[port] * 2**d)**2)
            for_time = []
            for time in (1, 5, 20):
                state = expm_multiply((-1j*time)*h, prep)
                p = abs(state)**2
                check(p.sum(), 1, 'passive release lost a port')
                for_time.append(p)
            readings.append(for_time)
        value = sum(c*law.phase(k) for k, c in enumerate(witness['coefficient_in_z']))
        check(leading[0]-leading[1], value if species == law.B else 0, 'shortest paths disagree with H^d')
        records[species.name] = np.asarray(readings)
    check(records['a'][0], records['a'][1], 'charge +2 saw a half-turn twist')
    return witness, records


def summary(loops):
    witness, readings = releases(loops)
    original, twisted = readings['b']
    port_probabilities = np.column_stack((original[:, witness['port']], twisted[:, witness['port']]))
    variation = abs(original - twisted).sum(axis=1)/2
    bounds = certificate(loops, witness['port'], native_records=readings['b'])
    if not bounds[-1]['selected_port_difference_lower_ppm']:
        raise ArithmeticError('the selected detector fails to resolve the twist at exposure 20')
    for i, bound in enumerate(bounds):
        if (variation[i] < bound['TV_lower_ppm']/10**6
                or abs(port_probabilities[i,0]-port_probabilities[i,1]) < bound['selected_port_difference_lower_ppm']/10**6):
            raise ArithmeticError('floating-point evolution disagrees with the integer lower bound')
    return {'first_arrival': witness, 'exposures': [1, 5, 20],
            'certified_free_readings': bounds,
            'selected_port_original_and_twisted': [[float(f'{p:.6g}') for p in row] for row in port_probabilities],
            'minus_three_all_port_TV': ['<1e-12' if v < 1e-12 else float(f'{v:.5g}') for v in variation]}
