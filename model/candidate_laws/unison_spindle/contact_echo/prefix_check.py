"""Audit every forecast by replaying the chosen launch with the opposite allocation."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...unison_loom import reader
from .. import clock_trial as trial, trial_booking as booking
from ..paired_signals import standalone
from . import panel, return_prefix as prefix, routes


def replay(c, words, flips, questions):
    """Batch the alternative prefixes. Only the marked allocation is inverted."""
    last = {(p.first, p.gate):t for t, group in enumerate(questions) for p in group}
    live = []
    loads = np.empty((0, c.n), int)
    for t, selected in enumerate(questions):
        new = sorted({(p.first, p.gate) for group in questions[t:t+prefix.MEMORY]
                      for p in group if p.first == t})
        m = len(live)
        live.extend(new)
        if not live:
            continue
        if new:
            loads = np.vstack((loads, np.tile(words[:, t, 0]//27, (len(new), 1))))
        bits = np.tile(flips[t], (len(live), 1))
        if new:
            bits[np.arange(m, len(live)), [g for _, g in new]] ^= 1
        for ids, i, j, _, _ in c.orders[1]:
            total = loads[:, i]+loads[:, j]
            loads[:, i] = (total+bits[:, ids])//2
            loads[:, j] = total-loads[:, i]
        if (loads.min(axis=1) != 0).any() or (loads.max(axis=1) != 2).any():
            raise ValueError('reversed comparison prevents the next report')
        previous = words[:, t, 2]//3 % 3
        location = {key:i for i, key in enumerate(live)}
        for p in selected:
            v = loads[location[p.first, p.gate]]
            a, b = c.order[p.relay]
            if (v[p.A] != previous[p.A] or abs(v[p.B]-previous[p.B]) != 1
                    or (v[a]+v[b]) % 2 == p.active or (previous[a]+previous[b]) % 2 != p.active):
                raise ValueError('invalid prefix witness')
        # A reversal is defined only up to the last question using it.
        # Later closing reports may have a different stopping decision.
        carry = [i for i, key in enumerate(live) if t < last[key]]
        live = [live[i] for i in carry]
        loads = loads[carry]


def check(info, tape):
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    grid = reader.layout(info)
    weights = prefix.response(c)
    live, queries = [], []
    for t in range(min(prefix.LIMIT, len(flips)-1)):
        live, group = prefix.survey(c, words[:, t], flips[t], weights, live, t)
        queries.append(group)
    replay(c, words, flips, queries)
    # Back-propagate closing weights through the reverse layer decomposition.
    adjoint = np.eye(c.n)
    first = np.zeros(len(c.order), bool)
    first[c.orders[0][0][0]] = True
    for ids, i, j, _, _ in reversed(c.orders[1]):
        i, j = i[~first[ids]], j[~first[ids]]
        adjoint[i] = adjoint[j] = .5*(adjoint[i]+adjoint[j])
    result = np.zeros((2, 8))
    left, right = grid.pair.T
    for r, group in enumerate(queries, 1):
        for arm in (0, 1):
            pairs = set()
            v = np.zeros(c.n)
            for p in group:
                if p.active != arm:
                    continue
                i, j = c.order[p.relay]
                if not first[p.relay] or v[p.A] or .5*(adjoint[i,p.A]-adjoint[j,p.A]) != p.weight:
                    raise ValueError('wrong return coefficient')
                e = c.index[p.relay]
                pairs.add(e)
                v[p.A] = p.weight*np.sign(tape['lo'][r, e]-tape['hi'][r, e])
            if not pairs:
                continue
            edge = v[left]-v[right]
            electric = edge@tape['close'][r]
            noise = 3.
            if r+1 < len(flips):
                electric = .5*electric+.25*(edge@tape['lo'][r+1]+edge@tape['hi'][r+1])
                noise = 1.5
            initial = np.asarray(info['initial_loads'])-1
            loads = words[:, r, 2].astype(int)//3 % 3-1
            result[arm] += [1, np.count_nonzero(v), len(pairs), v@v, v@loads,
                            v@initial+electric, abs(v).sum()**2, noise*(edge@edge)]
    return result


def part(root, name, pin):
    base = root/name/'loom'
    path = base/'manifest.json'
    if booking.digest(path) != pin:
        raise ValueError('wrong paired record')
    book = json.loads(path.read_bytes())
    return [check(*trial.read(base, k, book[k])[:2]) for k in panel.RELAYS[name]]


def check_totals(result, data):
    if result['starts'] != len(data):
        raise ValueError('different number of starts')
    if sha256(data[:, :, :3].astype('<i8').tobytes()).hexdigest() != result['counts_sha256']:
        raise ValueError('different forecast counts')
    for key, row in prefix.summarize(data).items():
        expected = result['tests'][key]
        for field in ('reports', 'questions', 'contacts', 'power'):
            if expected[field] != row[field]:
                raise ValueError(f'different {key} {field}')
        for meter in ('load', 'electric'):
            for k, v in row[meter].items():
                np.testing.assert_allclose(v, expected[meter][k], atol=1.e-9, rtol=0.)
    return int(data[:, :, 1].sum())


def verify(root, path, workers):
    result = json.loads(path.read_bytes())
    if result['kernel'] != standalone.KERNEL or result['receivers'] != [0, 319]:
        raise ValueError('wrong source')
    for name in panel.RELAYS:
        if booking.digest(root/name/'spindle'/'manifest.json') != result['manifests'][name]['spindle']:
            raise ValueError('wrong Spindle record')
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(part, root, name, result['manifests'][name]['loom'])
                for name in panel.RELAYS]
        data = np.concatenate([job.result() for job in jobs])
    return check_totals(result, data)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('summary', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    print(verify(args.root, args.summary, args.workers))
