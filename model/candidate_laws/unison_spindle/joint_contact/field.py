"""Cross-calibrate the first contact using the electric mean and loop readings."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.sparse import csr_matrix
from scipy.special import ndtri

from ...chime import sphere
from ...unison_loom import balance, reader
from .. import trial_booking as booking
from ..contact_phase import shared
from ..reunion_clocks.gain import bands
from . import bounds, panel, response, study

RISK = .0005
Z = float(-ndtri(RISK/2))
LIMIT = float(np.sqrt(.5*np.log(2/RISK)))


def moments(x, y, incidence):
    """Coefficients of the conditional score and its variance in v=b/(1+b)."""
    def covariance(u):
        return 3*balance.ALPHA*(incidence@(incidence.T@u))

    def gram(w, a):
        mat = w.T@a
        return np.array([mat[0, 0], mat[0, 1]+mat[1, 0], mat[1, 1]])

    weights = np.column_stack((y, covariance(x)/6-y))
    score = gram(weights, np.column_stack((x, -x-y)))
    variance = np.convolve(gram(weights, 6*weights), [1., -2., 1.])
    variance[2:] += gram(weights, covariance(weights))
    return np.r_[len(x), score, variance]


def contacts(info, tape, data):
    """Collapse all first-contact uses to one electric fall per edge and report."""
    grid = reader.layout(info)
    edge, _ = response.first(grid)
    # Use only the observed triggers to check the transactions.
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    ask = (words//27 != words//3 % 3).any(axis=2).T.astype(int)
    _, _, f, _, _, _, o, c, z, B = balance.observations(info, tape, ask)
    t, e = np.unique(np.stack((data['report'], edge[data['start']])), axis=1)
    if not len(t):
        return np.zeros(9)
    x = f[t, e]+o[t, e]-c[t, e]
    corners = np.nonzero(B)[1].reshape(len(B), 2)[e]
    at = grid.corners*t[:, None]+corners
    coef = B[e[:, None], corners]
    index = np.repeat(np.arange(len(e)), 2)
    C = csr_matrix((coef.ravel(), (index, at.ravel())), shape=(len(e), z.size))
    return moments(x, C@z.ravel(), C)


def estimate(values):
    score, variance = values[1:4], values[4:]
    roots = poly.polyroots(score)
    valid = sorted(float(x.real) for x in roots if abs(x.imag) < 1.e-10 and 0 < x.real < 1)
    ratio = valid[0]/(1-valid[0]) if valid else None
    diff = np.convolve(score, score)-Z**2*variance
    grid = np.linspace(0., 1., 65537)
    v = poly.polyval(grid, diff)
    guard = np.sum(abs(diff))*1.e-10 + np.sum(abs(poly.polyder(diff, 2)))/(8*65536**2)
    keep = np.minimum(v[1:], v[:-1]) <= guard
    return dict(contacts=int(values[0]), score=score.tolist(), variance=variance.tolist(),
                gain=ratio, cover=bands(grid, keep))


def calibration(root, workers):
    pins = json.loads(Path(shared.__file__).with_suffix('.json').read_bytes())['manifests']
    folder = root/'spindle'
    path = folder/'manifest.json'
    if booking.digest(path) != pins['spindle']:
        raise ValueError('different earlier Spindle panel')
    manifest = json.loads(path.read_bytes())
    if list(manifest) != shared.KEYS:
        raise ValueError('different calibration keys')
    jobs = [(folder, key, manifest[key]) for key in shared.KEYS]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        values = list(pool.map(ordinary, jobs))
    return dict(manifest=pins['spindle'], **estimate(np.sum(values, axis=0)))


def ordinary(job):
    folder, key, row = job
    info, tape, signs, seed = study.read(folder/'records'/key, row, 2)
    if key != f'L2-{seed}':
        raise ValueError('wrong calibration')
    return contacts(info, tape, response.collect(info, tape, signs[None]))


def joint(job):
    root, key = job
    path = root/key
    raw = (path/'manifest.json').read_bytes()
    record = json.loads(raw)['joint']
    info, tape, signs, seed = study.read(path/'joint'/'records'/key, record, int(key[1]))
    if seed != int(key[3:]):
        raise ValueError('wrong experiment')
    rows = response.collect(info, tape, signs[None])
    return rows, contacts(info, tape, rows), contacts(info, tape, rows[moving(rows)]), sha256(raw).digest()


def moving(data):
    return ((data['before'] == data['after']) & (data['after'] != 1)
            & (data['start'] != data['end']))


def quotient(hand, field):
    if hand['outside'] or any(a == 0 or b is None for a, b in field['cover']):
        return None
    return [[float(r.min()), float(r.max())] for h in hand['inside']
            for f in field['cover'] for r in [np.divide.outer(h, f)]]


def transfer(data, values, training, phase):
    observed = estimate(np.sum(values, axis=0))
    hand = phase['answers']['joint']
    result = dict(field=observed, angle_per_gain=quotient(hand, observed), compatible=False)
    if training['gain'] is None or observed['gain'] is None:
        return result
    model = response.Response(data)
    x, y = np.array(bounds.calibration()['spindle'])*observed['gain']/training['gain']
    p = model.probability(x, y)
    h = 1.e-5
    def slope(a, b):
        return (model.probability(x+a, y+b)-model.probability(x-a, y-b))/(2*h)
    contrasts = [slope(h, 0.), slope(0., h), p-model.probability(0., 0.)]
    checks = []
    for direction in contrasts:
        w = direction/max(1.e-12, np.linalg.norm(direction))
        checks.append(float(max(0., abs(w@(data['answer'][:, 0]-p))-bounds.TOL*abs(w).sum())))
    return dict(result, predictions=[float(x), float(y)], deviations=checks,
                compatible=bool(max(checks) <= LIMIT))


def run(earlier, experiment, study_path, workers):
    reference = json.loads(study_path.read_bytes())
    if (reference['kernel'] != panel.KERNEL or reference['arms'] != list(panel.ARMS)
            or reference['calibration_sha256'] != booking.digest(bounds.LEARNED)):
        raise ValueError('incompatible clock study')
    prior = calibration(earlier, workers)
    out = dict(training=prior, risk=RISK, cutoff=LIMIT, levels={})
    for level, keys in panel.KEYS.items():
        stats = reference['levels'][str(level)]
        jobs = [(experiment, k) for k in keys]
        with ProcessPoolExecutor(max_workers=workers) as pool:
            panels, values, selected, digests = zip(*pool.map(joint, jobs), strict=True)
        if sha256(b''.join(digests)).hexdigest() != stats['manifests_sha256']:
            raise ValueError('different experiment')
        data = np.concatenate(panels)
        group = dict(all=transfer(data, values, prior, stats['all']))
        if level == 2:
            group['moving'] = transfer(data[moving(data)], selected, prior, stats['moving'])
        out['levels'][level] = group
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('earlier', type=Path)
    parser.add_argument('experiment', type=Path)
    parser.add_argument('--study', type=Path, required=True, help='fresh clock study JSON')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    result = run(args.earlier, args.experiment, args.study, args.workers)
    args.out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
