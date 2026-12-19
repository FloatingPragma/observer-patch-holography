"""Bounds for one free rotation at any one place between reset and read."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import logit
from scipy.stats import binom

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from ...unison_weave.law import PLUS, TEST
from .. import clock
from . import integer, order, panel, study


def band(terms):
    sizes = np.abs(terms)
    total = sizes.sum(axis=-1)
    return np.maximum(0., 2*sizes.max(axis=-1)-total)**2, total**2


def intervals(path, openings, site):
    """Allow a rotation at every possible gap in turn, including inside a crossing."""
    prefixes = np.stack(path)
    forward = prefixes@PLUS
    backward = (TEST[site % 2].conj()@prefixes[-1])@reader.adjoint(prefixes)
    projected = forward[:, :3]@clock.AXIS
    fixed = np.sum(backward[:, :3]*projected, axis=1)
    plane = np.sum(backward[:, :3]*(forward[:, :3]-projected), axis=1)
    doublet = np.sum(backward[:, 3:]*forward[:, 3:], axis=1)
    terms = np.stack((fixed, plane, doublet), axis=1)
    lo, hi = band(terms)
    return (abs(terms.sum(axis=1))**2, lo[-1], hi[-1], lo[openings[-1]], hi[openings[-1]],
            lo.min(), hi.max())


def sweep(info, tape, mask, stopped):
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    i = grid.pair[:, 0]
    code = words[i, :, grid.slot[:, 0]].T
    gain = code//3 % 3-code//27
    exchange = (gain != 0) & ((code//27+code//9 % 3) % 2 == 1)
    mesh = connection.Mesh(info)
    paths = [[np.eye(5)] for _ in range(grid.n)]
    starts = [[] for _ in range(grid.n)]
    out = []
    error = 0.
    for t, fire in enumerate(mask):
        z = (tape['lo'][t]-tape['hi'][t])/np.sqrt(12)
        pulse = reader.pulses(ports.H[grid.port], z)
        if not t:
            link = pulse.copy()
            field = np.zeros_like(link)
        for k, path in enumerate(paths):
            starts[k].append(len(path)-1)
        for edges in grid.visits:
            for e in edges:
                a, b = grid.pair[e]
                x, y = paths[a], paths[b]
                x.append(pulse[e]@x[-1])
                y.append(pulse[e].conj().T@y[-1])
                if exchange[t, e]:
                    x.append(link[e]@x[-1])
                    y.append(link[e].conj().T@y[-1])
                    paths[a], paths[b] = y, x
                    starts[a], starts[b] = starts[b], starts[a]
        for home in np.flatnonzero(fire):
            check, *limits = intervals(paths[home], starts[home], home)
            error = max(error, float(abs(check-stopped[len(out)]).max()))
            out.append(limits)
            paths[home], starts[home] = [np.eye(5)], []
        link, field = mesh.step(link, field, gain[t])
    if not error <= 1.e-8:
        raise ArithmeticError('stopped and reversed predictions disagree')
    return np.array(out).reshape(len(out), 3, 2), error


def score(k, n, p, limits, exact):
    l, h = limits.T
    projected = np.clip(p, np.maximum(0., l-order.TOL), np.minimum(1., h+order.TOL))
    pick = np.flatnonzero(projected != p)
    # Condition on the settings. Orient each sign to give r > q.
    success = p[pick] > projected[pick]
    r = np.where(success, p[pick], 1-p[pick])
    q = np.where(success, projected[pick], 1-projected[pick])
    seen = np.where(success, k[pick], n-k[pick])
    ratio = logit(r)-logit(q)
    if not np.all(np.isfinite(ratio) & (ratio > 0.)):
        raise ArithmeticError('degenerate angle test')
    value = float(np.sum(seen*ratio+n*np.log((1-r)/(1-q))))
    result = dict(log_evidence=value, informative=len(pick), excludes=bool(value > np.log(1200)))
    if exact:
        weights = np.maximum(1, np.rint(10*ratio)).astype(int)
        observed = int(weights@seen)
        tail = weighted_tail(n, q, weights, observed)
        upper = integer.rounded_tail(n, q, weights, observed)
        if tail > float(upper)+1.e-10 or (tail < 1/1200) != (1200*upper < 1):
            raise ArithmeticError('integer audit changed the decision')
        result.update(weights=weights.tolist(), observed=observed, tail=tail,
                      rounded_tail=float(upper), excludes=bool(1200*upper < 1))
    return result


def weighted_tail(n, prob, weights, threshold):
    """Sum only positive contributions under the least favourable probabilities."""
    mass = np.ones(1)
    for p, w in zip(prob, weights, strict=True):
        terms = binom.pmf(np.arange(n+1), n, p)
        new = np.zeros(len(mass)+n*w)
        for i, t in enumerate(terms):
            new[i*w:i*w+len(mass)] += t*mass
        mass = new
    if not abs(mass.sum()-1.) <= 1.e-10:
        raise ArithmeticError('invalid weighted tail')
    return min(1., float(mass[threshold:].sum()))


def measure(base, earlier, fresh, experiment, workers, table):
    info, tape = study.match(base)
    model = order.prepare(info, tape)
    bands, check = sweep(info, tape, model.mask, model.probability[:, 0])
    original = json.loads((panel.HERE/'results.json').read_bytes())['manifests']
    first, a = study.collect(earlier, range(192), order.ARMS, workers, model)
    second, b = study.collect(fresh, panel.FRESH, order.ARMS, workers, model)
    control, c = study.collect(fresh, panel.CONTROL, ['stopped'], workers, model)
    if original != dict(archive=a, fresh=b, stopped=c):
        raise ValueError('different earlier hands')
    receipts = sha256()
    ref = json.loads((panel.HERE/'contrast.json').read_bytes())
    changed = ref['sign']
    observed = np.zeros(len(model.data), dtype=int)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [(experiment/str(i), ref['files_on_ordinary']) for i in range(289)]
        for i, (digest, signs) in enumerate(pool.map(study.read, jobs)):
            receipts.update(bytes.fromhex(digest))
            if i < 288:
                observed += signs[model.mask] > 0
    if receipts.hexdigest() != ref['manifests_sha256'] or model.labels(changed) != [66, 37, 78, 38]:
        raise ValueError('wrong analyser')
    p = model.probability[:, 1].copy()
    # Drop this sign for all arms, including the controls.
    bands[changed] = [0., 1.]
    earlier_rows = first | second | control
    counts = {arm: np.sum([row for (_, name), row in earlier_rows.items() if name == arm], axis=0)
              for arm in (*order.ARMS, 'stopped')}
    groups = dict(detector=(288, observed), combined=(576, observed+counts['spindle']),
                  loom=(288, counts['loom']), stopped=(48, counts['stopped']))
    cases = {}
    selected = set()
    for j, name in enumerate(('close', 'opening', 'any')):
        interval = bands[:, j]
        pick = np.flatnonzero(abs(np.clip(p, *interval.T)-p) > order.TOL)
        selected.update(pick)
        cases[name] = {arm: score(k, n, p, interval, j == 2) for arm, (n, k) in groups.items()}
        for entry in cases[name].values():
            if entry['informative'] != len(pick):
                raise ArithmeticError('unstable active set')
    with table.open('w', encoding='utf8', newline='') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow(['id', 'home', 'reset', 'destination', 'read', 'forecast',
                      'close_min', 'close_max', 'opening_min', 'opening_max', 'any_min',
                      'any_max', *groups])
        for i in sorted(selected):
            out.writerow([i, *model.labels(i), p[i], *bands[i].ravel(),
                          *[count[i] for _, count in groups.values()]])
    return dict(records_sha256=ref['manifests_sha256'], signs=len(p)-1,
                calibration_error=check, cases=cases)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base', type=Path)
    parser.add_argument('earlier', type=Path)
    parser.add_argument('fresh', type=Path)
    parser.add_argument('experiment', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--table', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = measure(args.base, args.earlier, args.fresh, args.experiment, args.workers, args.table)
    args.out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
