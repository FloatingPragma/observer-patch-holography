"""Forecast a contribution back at the sender using the preceding reports only."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance
from .. import trial_booking as booking
from ..paired_signals import standalone
from ..registration import fresh, split
from . import panel, routes

MEMORY = 10
LIMIT = 48
RISK = .002


@dataclass(frozen=True)
class Probe:
    A: int
    B: int
    first: int
    gate: int
    relay: int
    weight: float
    active: int


def response(c):
    """Columns of the remaining mean map for a unit difference at an opening pair."""
    layers = c.orders[0]
    step = np.eye(c.n)
    for _, i, j, _, _ in layers[1:]:
        step[i] = step[j] = .5*(step[i]+step[j])
    gates, i, j, _, _ = layers[0]
    return {int(g):(.5*(step[:, a]-step[:, b])).tolist()
            for g, a, b in zip(gates, i, j, strict=True)}


def survey(c, past, comparisons, weights, live, t):
    """Process report t and select questions for t+1 without reading it."""
    pair = c.order
    n = len(pair)
    loads = past[:, 2]//3 % 3
    # A two-unit change can remove at most one vacancy and one double.
    # This proves continued activity on the changed prefix.
    if min(np.sum(loads == a) for a in (0, 2)) < 2:
        return [], []
    word = past[c.ends[0], c.slots[0]]
    sums = (word//27+word//9 % 3).tolist()
    bits = comparisons.tolist()
    for gate, m in enumerate(sums):
        if m % 2:
            live.append((t, gate, 1-2*bits[gate], c.after[gate], pair[gate]))
    kept, best = [], {}
    for first, g, change, next_pair, ends in live:
        pending, at = list(next_pair), list(ends)
        while min(pending) < n and pending[0] != pending[1]:
            j = int(pending[1] < pending[0])
            k = pending[j]
            inc = change*(1-2*j)
            wire = int((sums[k]+(inc > 0)) % 2 != bits[k])
            pending[j] = c.after[k][wire]
            at[j] = pair[k][wire]
        if pending[0] == pending[1]:
            continue
        future = [h-n for h in pending]
        if t-first+1 < MEMORY:
            kept.append((first, g, change, future, at))
        for j, h in enumerate(future):
            if h not in weights:
                continue
            A, B = pair[g][j], at[j]
            w = weights[h][A]
            if not w or c.distance[A, B] < 3 or at[1-j] == A:
                continue
            a, b = pair[h]
            active = int((loads[a]+loads[b]) % 2)
            proposal = Probe(A, B, first, g, h, w, active)
            old = best.get((active, A))
            if old is None or abs(w) > abs(old.weight):
                best[active, A] = proposal
    return kept, list(best.values())


def record(info, tape):
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    outward = balance.design(info)[0]
    initial = np.asarray(info['initial_loads'])-1
    weights = response(c)
    data = np.zeros((2, 8))
    live = []
    for t in range(min(LIMIT, len(flips)-1)):
        live, questions = survey(c, words[:, t], flips[t], weights, live, t)
        if not questions:
            continue
        r = t+1
        close = words[:, r, 2].astype(int)//3 % 3-1
        electric = tape['close'][r]
        variance = 3.
        if r+1 < len(flips):
            electric = .5*electric+.25*(tape['lo'][r+1]+tape['hi'][r+1])
            variance = 1.5
        for arm in (0, 1):
            selected = [p for p in questions if p.active == arm]
            if not selected:
                continue
            v = np.zeros(c.n)
            for p in selected:
                v[p.A] = p.weight*(2*int(flips[r, p.relay])-1)
            edge = v@outward
            data[arm] += [1, len(selected), len({p.relay for p in selected}),
                          v@v, v@close, v@initial+edge@electric,
                          abs(v).sum()**2, variance*(edge@edge)]
    return data


def summarize(data):
    result = {}
    for name, row in zip(('even', 'odd'), data.sum(axis=0), strict=True):
        n, questions, relays, power, load, field, var, noise = row
        report = dict(reports=int(n), questions=int(questions),
                      contacts=int(relays), power=float(power))
        for meter, value, v, rate in (('load', load, var, .07),
                                      ('electric', field, var+noise, .055)):
            width = np.log(2/RISK)/rate+.5*rate*v
            interval = [(value-width)/power, (value+width)/power] if power else None
            report[meter] = dict(sum=value, variance_bound=v, interval=interval)
        result[name] = report
    return result


def part(root, name):
    base = root/name
    pins = {a:booking.digest(base/a/'manifest.json') for a in fresh.ARMS}
    values = [record(info, tape) for _, info, tape, _, _ in
              split.deliveries(base, keys=panel.RELAYS[name], manifests=pins)]
    return pins, values


def run(root, workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(part, root, name) for name in panel.RELAYS]
        pins, cases = zip(*(job.result() for job in jobs), strict=True)
    data = np.concatenate(cases)
    return dict(kernel=standalone.KERNEL, receivers=[0, 319], starts=len(data),
                manifests=dict(zip(panel.RELAYS, pins, strict=True)),
                counts_sha256=sha256(data[:, :, :3].astype('<i8').tobytes()).hexdigest(),
                tests=summarize(data))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    body = json.dumps(run(args.root, args.workers), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
