"""Three-coordinate source and angular work on actual finite guide products."""
from itertools import product
from math import factorial

import numpy as np
from scipy.fft import dstn
from scipy.sparse import coo_matrix, diags, eye, kron
from scipy.sparse.linalg import eigsh

from ...row_20.three_guides.apparatus import green
from ..bulk_dispersion.gate import BETA, VECTORS, physical_rotation
from .readout import work_banks

EDGE = (2, 3)
SUM = (VECTORS[2] + VECTORS[3]) / 4
CROSS = np.cross(VECTORS[2], VECTORS[3]) / 8


def hand(hit):
    contrast = np.sqrt(2.) * np.asarray(hit)
    # The turn generator has two perpendicular real three-vector components.
    return BETA * contrast * np.sqrt(SUM @ SUM + contrast**2 * (CROSS @ CROSS))


def hit_field(radius):
    """P_x(hit 0 before a wall), measured in the same clock at every x."""
    width = 2 * radius - 1
    origin = radius - 1
    delta = np.zeros((width,) * 3)
    delta[origin, origin, origin] = 1.
    wave = 4 * np.sin(np.pi * np.arange(1, width+1) / (4*radius))**2
    symbol = wave[:, None, None] + wave[None, :, None] + wave[None, None, :]
    potential = dstn(dstn(delta, type=1, norm='ortho') / symbol, type=1, norm='ortho')
    return potential / potential[origin, origin, origin]


def representatives(radius, odd):
    return np.asarray([(a, b, c) for a in range(int(odd), radius)
                       for b in range(radius if odd else a+1) for c in range(b+1)], dtype=np.int32)


def multiplicity(coords, odd):
    a, b, c = coords.T
    signs = 2**np.sum(coords != 0, axis=1)
    if odd:
        return signs * np.where(b == c, 1, 2)
    permutations = np.where(a == c, 1, np.where((a == b) | (b == c), 3, factorial(3)))
    return signs * permutations


def canonical(coords, odd):
    positive = np.abs(coords)
    if odd:
        positive[:, 1:] = np.sort(positive[:, 1:], axis=1)[:, ::-1]
        return positive
    return np.sort(positive, axis=1)[:, ::-1]


def reduced(radius, odd):
    coords = representatives(radius, odd)
    mult = multiplicity(coords, odd)
    count = len(coords)
    addr = np.full((radius,)*3, -1, dtype=np.int32)
    addr[tuple(coords.T)] = np.arange(count)
    rows, cols, data = [np.arange(count)], [np.arange(count)], [np.full(count, 6.)]
    for axis, step in product(range(3), (-1, 1)):
        shift = coords.copy()
        shift[:, axis] += step
        live = np.max(shift, axis=1) < radius
        if odd:
            live &= shift[:, 0] != 0
        index = np.flatnonzero(live)
        targets = addr[tuple(canonical(shift[live], odd).T)]
        assert np.min(targets) >= 0
        rows.append(index)
        cols.append(targets)
        data.append(-np.sqrt(mult[index] / mult[targets]))
    mat = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                     shape=(count, count)).tocsr()
    asymmetry = mat-mat.T
    assert np.max(np.abs(asymmetry.data), initial=0) < 2e-14
    return coords, mult, mat, addr


def solve(mat, radius, coords, potential, exchange):
    work = exchange * mat / 2 - diags(potential, format='csr')
    # Overlap the whole symmetry sector, including radially excited modes.
    v0 = np.random.default_rng(313141).normal(size=len(coords))
    levels, waves = eigsh(work, k=3, which='SA', v0=v0, tol=2e-11)
    residuals = np.linalg.norm(work @ waves - waves * levels, axis=0)
    radii = np.sqrt((coords**2).sum(axis=1))
    tails = (np.max(coords, axis=1) >= .8*radius)
    prob = np.abs(waves)**2
    record = dict(energies=levels.tolist(), residuals=residuals.tolist(), mean_radius=(radii @ prob).tolist(),
                  outer_fifth_probability=prob[tails].sum(axis=0).tolist(), components=len(coords))
    return levels, waves, record


def independent_cube():
    radius = 4
    n = 2*radius-1
    one = diags([-np.ones(n-1), 2*np.ones(n), -np.ones(n-1)], [-1, 0, 1], format='csr')
    two = kron(one, eye(n))+kron(eye(n), one)
    lap = kron(one, eye(n*n))+kron(eye(n), two)
    hit = hit_field(radius)
    direct = lap @ hit.reshape(-1)
    noncentral = np.delete(direct, len(direct)//2)
    errors = [float(np.max(np.abs(noncentral)))]
    mesh = np.indices((n,)*3).reshape(3, -1).T - radius + 1
    for odd in (False, True):
        coords, mult, compact, addresses = reduced(radius, odd)
        keep = mesh[:, 0] != 0 if odd else np.ones(len(mesh), dtype=bool)
        ids = addresses[tuple(canonical(mesh[keep], odd).T)]
        sign = np.sign(mesh[keep, 0]) if odd else np.ones(len(ids))
        lift = coo_matrix((sign / np.sqrt(mult[ids]), (np.flatnonzero(keep), ids)),
                          shape=(n**3, len(coords))).tocsr()
        diff = lap @ lift - lift @ compact
        errors.append(float(np.max(np.abs(diff.data), initial=0)))
        work = BETA * lap / 2 - diags(hand(hit.ravel()))
        rw = BETA * compact / 2 - diags(hand(hit[tuple((coords+radius-1).T)]))
        diff = work @ lift - lift @ rw
        errors.append(float(np.max(np.abs(diff.data), initial=0)))
    assert max(errors) < 1e-12
    return errors


def comparisons(radius, field, exchange):
    sectors, interp = {}, {}
    for name, odd in [('even', False), ('odd_x', True)]:
        coords, mult, lap, index = reduced(radius, odd)
        potential = hand(field[tuple((coords+radius-1).T)])
        levels, waves, rec = solve(lap, radius, coords, potential, exchange)
        rec['two_station_work'] = work_banks(lap, waves, potential, exchange)
        sectors[name] = rec
        interp[name] = coords, mult, index, levels, waves
    pcoords, pmult, _, p, pwave = interp['odd_x']
    _, smult, sindex, s, swave = interp['even']
    sid = sindex[tuple(canonical(pcoords, False).T)]
    # Signed x weights times odd parity have the same sign on reflected points.
    dip = (pcoords[:, 0] * np.sqrt(pmult/smult[sid]) * swave[sid, 0]) @ pwave
    gap = (p[1]-s[0]) / (p[0]-s[0])
    positive_free = 3 * exchange * (1-np.cos(np.pi/(2*radius)))
    return dict(sectors=sectors, free_even_floor=positive_free,
                free_odd_floor=exchange*(3-2*np.cos(np.pi/(2*radius))-np.cos(np.pi/radius)),
                reversed_hand_lower_bound=positive_free,
                ground_to_odd_dipole_amplitudes_abs=np.abs(dip).tolist(),
                ground_to_second_odd_over_first_odd=float(gap),
                successive_odd_binding_over_ground=(p / s[0]).tolist(),
                second_even_minus_first_odd=float(s[1]-p[0]),
                three_even_transition_ratio=float((s[2]-s[0])/(s[1]-s[0])))


def calibrated_source(radius, guides, diffusion, rngs):
    field = hit_field(radius)
    coords = representatives(radius, False)
    hit = field[tuple((coords+radius-1).T)]
    exposure = 2**42
    margin = np.sqrt(np.log(2*2*len(hit)/.01)/(2*exposure))
    lipschitz = BETA * np.sqrt(2) * (np.linalg.norm(SUM)+2*np.sqrt(2)*np.linalg.norm(CROSS))
    max_difference, readings = [], []
    points = [(0, 0, 0), (1, 0, 0), (3, 0, 0), (5, 5, 0), (6, 6, 6),
              (radius//2, 1, 0), (radius-2, radius-2, 0)]
    stations = []
    for rng in rngs:
        counts = rng.binomial(exposure, np.clip(hit, 0., 1.))
        max_difference.append(float(np.max(np.abs(hand(counts / exposure)-hand(hit)))))
        lookup = {tuple(k):int(m) for k, m in zip(coords, counts, strict=True)}
        stations.append([lookup[p] for p in points])
    for i, p in enumerate(points):
        exact = float(field[tuple(np.array(p)+radius-1)])
        check = green(radius, diffusion, p, (0, 0, 0)) / green(radius, diffusion, (0, 0, 0), (0, 0, 0))
        turn = physical_rotation(EDGE, np.sqrt(2)*exact)
        measured = float(np.max(np.angle(np.linalg.eigvals(turn))))
        assert abs(check-exact) < 4e-14 and abs(measured-hand(exact)) < 4e-14
        readings.append(dict(address=list(p), physical_starts=[int(guides[k][radius+j]) for k, j in enumerate(p)],
                             first_hit=exact, checked_green=check, phase=measured,
                             hit_counts=[s[i] for s in stations]))
    assert np.min(field) > 0 and np.max(field) <= 1+2e-14
    return field, dict(orbit_addresses=len(coords), launches_per_orbit_per_station=exposure, seeds=[314107, 314117],
                       familywise_confidence_per_board=.99, hit_half_width=margin, uniform_energy_half_width=lipschitz*margin,
                       realized_max_posted_energy_error=max_difference, witness_readings=readings)
