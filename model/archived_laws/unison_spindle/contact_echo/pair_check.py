"""Check the joint clock evidence by following each selected hand in slot order."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
import json
from math import log, prod
from pathlib import Path

import numpy as np

from ...chime import sphere
from .. import trial_booking as booking
from ..paired_signals import standalone
from ..registration import predict, replay, split
from . import meters, panel, timing

HERE = Path(__file__).parent


def event(station, p, j, competitor, enclosed):
    readings = [(p[q, j], p[q, competitor], answers[j])
                for q, full, answers in station if full or not enclosed]
    if not readings:
        return None
    ids = sorted(readings, key=lambda a: -abs(a[0]-a[1]))[:10]

    def probability(word, col):
        return prod(a[col] if b else 1-a[col] for a, b in zip(ids, word, strict=True))

    alt = null = 0.
    for word in product((False, True), repeat=len(ids)):
        n, d = probability(word, 0), probability(word, 1)
        if n > d:
            alt += n
            null += d
    answers = [u[2] for u in ids]
    return alt, null, int(probability(answers, 0) > probability(answers, 1))


def factor(first, second):
    if first is None or second is None:
        return 0.
    a, s, x = first
    b, t, y = second
    low, high = 0., min(16., .99/max((1-s)*t, (1-t)*s, 1.e-10))
    for _ in range(32):
        m = (high+low)*.5
        grad = 0.
        for k, r in product(range(2), repeat=2):
            wt = (a if k else 1-a)*(b if r else 1-b)
            delta = (k-s)*(r-t)
            grad += wt*delta/(1+m*delta)
        if grad > 0:
            low = m
        else:
            high = m
    return log(1+low*(x-s)*(y-t))-log(1+low*1.e-6)


def destination(partners, words, site, t):
    """Trace one incoming hand at its firing report, using only local slots."""
    slot = 0
    while slot < 3:
        w = int(words[site, t, slot])
        if w//27 != w//3 % 3 and abs(w//27-w//9 % 3) == 1:
            old = site
            site = partners[old][slot]
            slot = partners[site].index(old)
        slot += 1
    return site


def check(info, tape, h, g, trips, learned):
    n = min(len(h), 48)
    fire = h[:n] != 0
    positions = (fire.cumsum()-1).reshape(fire.shape)
    words = sphere._codes(info).reshape(fire.shape[1], -1, 3)
    scale = np.ones((*fire.shape, 5))
    pairs, seen = [], set()
    counts = np.zeros((2, 4), int)
    for r in trips:
        pair = []
        for j, (sta, start, end) in enumerate((('A', 'launch', 'back'), ('B', 'receive', 'release'))):
            site, lo, hi = r[sta], r[start], r[end]
            counts[j, 0] += hi-lo
            scale[lo+1:hi+1, site, 2:] = 0.
            prev = -1
            group = []
            for t in np.flatnonzero(fire[:, site]):
                turns = min(t, hi)-max(prev, lo)
                full = prev >= lo and t <= hi
                prev = t
                if turns <= 0:
                    continue
                scale[t, site, 4] += turns
                dest = destination(info['partners'], words, site, t)
                if not fire[t, dest] or (t, dest) in seen:
                    raise ValueError('missing or reused sign')
                seen.add((t, dest))
                group.append((positions[t, dest], full, (h[t, dest] > 0, g[t, dest] > 0)))
                counts[j, 1:] += (turns, 1, int(full))
            pair.append(group)
        pairs.append(pair)
    angles = np.vstack([learned, timing.NATIVE, timing.NATIVE[0]])
    p = replay.direct(info, tape, angles, scale=scale, all_signs=True)
    scores = {}
    for j, arm in enumerate(('spindle', 'loom')):
        for name in ('stopped', 'enclosed', 'deferred'):
            if name == 'deferred' and j:
                continue
            col = 4 if name == 'deferred' else j+2
            scores[arm+'_'+name] = [
                factor(*(event(s, p, j, col, name == 'enclosed') for s in pair)) for pair in pairs]
    return counts, scores


def part(root, records, name, pins):
    learned = timing.calibration()
    counts = np.zeros((2, 4), int)
    scores = {}
    for key, info, tape, h, g in split.deliveries(root/name, keys=panel.GROUPS[name], manifests=pins):
        trips = records[key]['trips']
        if trips:
            steps, block = check(info, tape, h, g, trips, learned)
            counts += steps
            for k, values in block.items():
                scores.setdefault(k, []).extend(values)
    return counts, scores


def verify(root, markers, workers):
    result = json.loads((HERE/'study.json').read_bytes())
    raw = markers.read_bytes()
    if (sha256(raw).hexdigest() != result['markers_sha256']
            or result['kernel'] != standalone.KERNEL
            or result['calibration'] != booking.digest(predict.HERE/'learned.json')):
        raise ValueError('changed marker file, replay kernel or calibration')
    records = json.loads(raw)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(part, root, {k:records[k] for k in keys},
                            name, result['manifests'][name]) for name, keys in panel.GROUPS.items()]
        data = [j.result() for j in jobs]
    np.testing.assert_array_equal(sum(a for a, _ in data), [
        [d['turns'], d['covered'], d['all']['signs'], d['enclosed']['signs']]
        for d in (result['clocks'][k] for k in ('A', 'B'))])
    errors = []
    for k, row in result['paired'].items():
        v = sorted([x for _, d in data for x in d[k]], reverse=True)
        number = next(i for i in range(len(v)+1)
                      if sum(v[i:]) <= log(1/meters.RISK)+.000001)
        if number != row['minimum_exceptions'] or len(v) != row['pairs']:
            raise ValueError('changed joint conclusion')
        errors.append(abs(row['log_e']-sum(v)))
    if not max(errors) < 1.e-5:
        raise ArithmeticError('different paired evidence')
    return max(errors)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('markers', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    print(verify(args.root, args.markers, args.workers))
