"""Identify the sign from actual reflected readings on the paired Collider panel."""

import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
import zlib

import numpy as np
from scipy.stats import binom

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_loom import connection, reader
from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, split
from . import mirror

KEYS = [f'L2-{seed}' for seed in range(1538093, 1634093, 1000)]
RECEIPT = Path(__file__).with_name('reflections.json')
METERS = ('ring', 'electric')
TESTS = ('far_sum', 'far_difference', 'until_return', 'early', 'near')


def reverse(info, tape, grid, words, changes):
    """Check both orders of disjoint reversals and return the alternative selection inputs."""
    visits, order, index, _, _ = appointments(info)
    lo, hi = tape['lo'].copy(), tape['hi'].copy()
    expected = mirror.gains(grid, words)
    changed = words.copy()
    orders = [sphere._layers(order, visits, rev) for rev in (False, True)]
    for t, ids in changes:
        bits = (lo[t, ids] > hi[t, ids]).astype(int)
        lo[t, ids], hi[t, ids] = hi[t, ids], lo[t, ids]
        expected[t:t+2, ids] += np.array([1, -1])[:, None]*(1-2*bits)
        for rev, layers in enumerate(orders):
            loads = words[:, t, 0]//27
            for k in (t, t+1):
                winners = (lo[k, index] > hi[k, index]).astype(np.uint8)
                step = sphere._pass(loads, layers, winners)
                flags = int((loads == 0).any())+2*int((loads == 2).any())
                if flags != info['stop_flags'][k+1]:
                    raise ValueError('stop changed')
                if rev:
                    np.testing.assert_array_equal(changed[:, k], step)
                changed[:, k] = step
            np.testing.assert_array_equal(loads, words[:, t+1, 2]//3 % 3)
    np.testing.assert_array_equal(mirror.gains(grid, changed), expected)
    raw = changed.tobytes()
    other = dict(info, records=base64.b64encode(zlib.compress(raw)).decode(),
                 records_sha256=sha256(raw).hexdigest())
    return other, dict(lo=lo, hi=hi), changed


def audit(info, tape, available, launch):
    """Change one comparator, then rebuild both legal orders and the selection."""
    t, e = launch.t, launch.e
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    other, comparison, _ = reverse(info, tape, grid, words, [(t, [e])])
    alt = mirror.select(other, comparison, available)
    if alt is None or (alt.t, alt.e) != (t, e):
        raise ValueError('selection reveals answer')
    np.testing.assert_array_equal(launch.ledger, alt.ledger)
    np.testing.assert_array_equal(launch.initial, alt.initial)


def record(info, tape, available):
    launch = mirror.select(info, tape, available)
    row = dict(reports=info['passes'])
    if launch is None:
        return row
    audit(info, tape, available, launch)
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    view = available[launch.e]
    cut = mirror.templates(grid, mesh, launch.until_return())
    full = mirror.templates(grid, mesh, launch)
    count = full[0].shape[1]
    measured = mirror.observe(tape, launch.t, count)
    for i, meter in enumerate(METERS):
        detector = getattr(view, meter)
        # At lag j the changed link can reach at most j-1 corner adjacencies.
        ahead = detector.distance[None, :] >= np.arange(1, count+1)[:, None]
        np.testing.assert_array_equal(full[i][0][ahead], full[i][1][ahead])
        decisions = mirror.classify(detector, full[i], cut[i], measured[i])
        row[meter] = [decisions[key] for key in TESTS]
    sign = 2*int(tape['lo'][launch.t, launch.e] > tape['hi'][launch.t, launch.e])-1
    row.update(report=launch.t+1, seam=launch.e, sign=sign)
    return row


def summarize(records):
    output = {}
    for meter in METERS:
        scores = {}
        for j, name in enumerate(TESTS):
            signed = [r['sign']*r[meter][j] for r in records.values() if 'sign' in r]
            yes, no = signed.count(1), signed.count(-1)
            scores[name] = dict(correct=yes, wrong=no, abstain=len(records)-yes-no,
                                tail=float(binom.sf(yes-1, yes+no, .5)))
        output[meter] = scores
    return output


def run(root, pins):
    records = {}
    for key, info, tape, _, _ in split.deliveries(root, keys=KEYS, manifests=pins):
        if not records:
            faces = info['faces']
            available = mirror.mirrors(info)
        if info['faces'] != faces:
            raise ValueError('different detector addresses')
        records[key] = record(info, tape, available)
    return dict(kernel=KERNEL, manifests=pins, tests=TESTS, mirrors=len(available),
                results=summarize(records), records=records)


def save(path, results):
    with path.open('x', encoding='utf8', newline='\n') as out:
        # Keep each settlement on a single line for review.
        rows = results['records']
        header = {k:v for k, v in results.items() if k != 'records'}
        out.write(json.dumps(header, allow_nan=False, indent=2)[:-2])
        out.write(',\n  "records": {\n')
        out.write(',\n'.join(f'    "{k}": {json.dumps(v, allow_nan=False)}'
                             for k, v in rows.items()))
        out.write('\n  }\n}\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--register', action='store_true')
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.root, args.generate, KEYS)
    if args.register:
        pins = {a:booking.digest(args.root/a/'manifest.json') for a in fresh.ARMS}
    else:
        pins = json.loads(RECEIPT.read_bytes())['manifests']
    results = run(args.root, pins)
    if args.register:
        save(RECEIPT, results)
    elif json.loads(RECEIPT.read_bytes())['records'] != results['records']:
        raise ValueError('failed to reproduce the signs')
    print(json.dumps(results['results'], indent=2))
