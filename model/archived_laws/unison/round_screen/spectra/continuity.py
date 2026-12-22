"""Do the reconstructed coherent angular patterns recur in two withheld windows?"""
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import sph_harm_y

from .. import bands, latitude
from .coherence import basis, forecast, reference, REPEATS
from .catalogue import LATITUDE, NAMES, TICK


def harmonics(ell, polar, phi):
    return np.stack([sph_harm_y(ell, m, polar, phi)
                     for m in range(-ell, ell+1)], axis=1)


def rule():
    # Inputs have total angular degree <= 4. A product with a test harmonic
    # has degree <= 8. Nine azimuths and five Gaussian nodes suffice.
    mu, weight = leggauss(5)
    theta = np.arccos(mu).repeat(9)
    phi = np.tile(np.arange(9)*2*np.pi/9, 5)
    grid = [harmonics(i, theta, phi) for i in range(5)]
    return weight.repeat(9)*2*np.pi/9, grid


def angular(ell, xyz, area, modes):
    harmonics_on_chart = harmonics(ell, np.arccos(np.clip(xyz[:, 2], -1, 1)),
                                   np.arctan2(xyz[:, 1], xyz[:, 0]))
    M = harmonics_on_chart * np.sqrt(area[:, None])
    coeff, _, rank, _ = np.linalg.lstsq(M, modes, rcond=None)
    if rank < 2*ell+1:
        raise ValueError("unresolved angular basis")
    return coeff, float(np.linalg.norm(M @ coeff-modes, ord=2))


def phasors(k, rate, close, slices):
    """Analytic displacement in the common opening convention, once per window."""
    theta = 2*np.arcsin(bands.H*np.sqrt(k)/2)
    X = basis(theta, np.arange(1, len(rate)+1))
    y = np.stack((rate, close))
    weights = np.array([2., 1.])
    out = []
    for s in slices:
        B = X[:, :, s]
        gram = np.einsum('d,ditk,djtk->kij', weights, B, B)
        rhs = np.einsum('d,ditk,dtk->ki', weights, B, y[:, s])
        a, b = np.linalg.solve(gram, rhs[..., None])[..., 0].T
        out.append((b+1j*a)/(2*np.sqrt(k)))
    return np.stack(out)


def extend(angles, modes):
    """Isolate one sum-frequency tuple. Keep every allowed magnetic component."""
    w, grid = rule()
    product = np.prod([angles[ell] for ell in modes], axis=0)
    n = sum(modes)+len(modes)//2-1
    pieces = []
    for ell in range(sum(modes)%2, sum(modes)+1, 2):
        radial = latitude._radial(n, ell, LATITUDE)
        if (n, ell) == (2, 0):
            radial = 0.
        pieces.append(radial*(product*w) @ grid[ell].conj())
    return np.concatenate(pieces, axis=-1)


def compare(coeff):
    ref = coeff[0]
    if np.linalg.norm(ref) == 0:
        raise ValueError("zero template")
    err = np.linalg.norm(coeff[1:]-ref, axis=1)/np.linalg.norm(ref)
    return err.tolist()


def assess(row, data, best):
    # No calibration at L0–L2 is used for the latitude comparison.
    eligible = [b['ell'] for b in row['bands'] if 'passed' in b]
    n = row['writes']
    mid = n//2
    last = mid + (n-mid+1)//2
    slices = [slice(0, mid), slice(mid, last), slice(last, n)]
    _, grid = rule()
    readings, errors, f = {}, {}, {}
    passes = {}
    for ell in eligible:
        g = bands.groups()[ell]
        M, error = angular(ell, data['xyz'], data['area'], data['modes'][:, g])
        errors[ell] = error
        k = data['k'][g]
        obs = np.stack((data['rate'][:, g], data['close'][:, g]))
        theta = 2*np.arcsin(bands.H*np.sqrt(k)/2)
        # Add a coherent zonal signal pointing along the polar axis on a copy.
        # Normalize the total input rate amplitude in each shell.
        ray = np.linalg.solve(M, np.eye(len(k))[ell]).real
        ray /= np.linalg.norm(ray)
        wave = basis(theta, np.arange(1, n+1))[:, 0]*ray
        broken = wave.copy()
        broken[:, mid:] *= -1
        samples = reference(k, data['drive'][:, g],
                            np.random.default_rng([5291, int(row['key'].split('-')[1]), ell]), REPEATS)
        all_data = np.concatenate(([obs, obs+80*wave, obs+800*wave, obs+800*broken], samples))
        passes[ell] = forecast(all_data, theta)[0] > 0
        if (passes[ell][0] != row['bands'][ell]['passed']
                or sum(passes[ell][4:]) != row['bands'][ell]['null_passes']):
            raise ValueError("unmatched input forecasts")
        z = np.stack([phasors(k, r, c, slices) for r, c in all_data])
        readings[ell] = z @ M.T @ grid[ell].T
        f[ell] = 2*np.arcsin(bands.H*np.sqrt(k)/2)/(2*np.pi*TICK)
    results = []
    for order in [2, 4]:
        for modes in combinations_with_replacement(eligible, order):
            degree = sum(modes)+order//2-1
            if degree > 4:
                continue
            output = extend(readings, modes)
            err = compare(output[0])
            inputs = all(row['bands'][m]['passed'] for m in modes)
            lengths = np.linalg.norm(output, axis=-1)
            gain = lengths[:, 1:]/lengths[:, :1]
            u = output/lengths[:, :, None]
            align = np.sum(u[:, 1:]*u[:, :1].conj(), axis=-1).real
            max_errors = np.max(np.linalg.norm(output[:, 1:]-output[:, :1], axis=-1)
                                / lengths[:, :1], axis=1)
            passed = np.logical_and.reduce([passes[m] for m in modes])
            good = passed & (max_errors<=.25)
            # Repeat selection over every eligible run, degree and tuple.
            selected = np.where(passed, align.min(axis=1), -1.)
            np.maximum(best, selected, out=best)
            results.append(dict(degree=degree, name=NAMES[degree], modes=list(modes),
                                channel='alpha' if order == 2 else 'beta',
                                input_forecasts=inputs, relative_errors=err,
                                norm_ratios=gain[0].tolist(), alignment=align[0].tolist(),
                                injected_80=bool(good[1]), injected_800=bool(good[2]),
                                inverted_800=bool(good[3]), null_passes=int(sum(good[4:])),
                                null_alignment_at_least_as_good=int(sum(
                                    align[4:].min(axis=1)>=min(align[0]))),
                                passed=bool(inputs and max(err)<=.25),
                                frequency_bracket_hz=[float(sum(op(f[m]) for m in modes))
                                                      for op in (min, max)]))
    return dict(key=row['key'], writes=n, start_indices=[0, mid, last], angular_errors=errors,
                results=results)


def run(cache, coherence):
    rows = []
    best = np.full(4+REPEATS, -1.)
    for r in coherence['runs']:
        if r['key'][:2] not in ('L3', 'L4'):
            continue
        with np.load(cache/(r['key']+'.npz'), allow_pickle=False) as data:
            if str(data['active']) != r['sha256']:
                raise ValueError("different delivered history")
            rows.append(assess(r, data, best))
    all_tests = [v for r in rows for v in r['results']]
    counts = {str(t): sum(x['input_forecasts'] and max(x['relative_errors'])<=t
                          for x in all_tests) for t in (.1, .25, .5, 1.)}
    return dict(runs=rows, tests=len(all_tests), counts=counts, latitude_degrees=30,
                controls={k:sum(v[k] for v in all_tests) for k in
                          ('injected_80','injected_800','inverted_800','null_passes')},
                repeats=REPEATS, best_alignment=float(best[0]),
                search_null_at_least_as_good=int(sum(best[4:]>=best[0])),
                search_null_maxima=best[4:].tolist(),
                scope="Exploratory coherent displacements. Finite optical phase calibration. No occupation or lifetime inferred.")


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('cache', type=Path)
    path = Path(__file__)
    record = run(ap.parse_args().cache, json.loads(path.with_name('coherence.json').read_text()))
    path.with_suffix('.json').write_text(json.dumps(record, indent=2, allow_nan=False)+'\n')
    print(record['tests'], record['counts'])
