"""Audit deliveries, freeze designs on disk, then score once per comparison."""
import argparse
import json
import math
from pathlib import Path
import time

from flint import arb, ctx
import numpy as np

from .. import trial_booking as booking
from . import calibrate, envelope as env, envelope_support as ball, fresh, predict, receiver, split


def check(actual, expected):
    if type(actual) is not type(expected):
        raise ValueError('type drift')
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError('field drift')
        for k, v in expected.items():
            check(actual[k], v)
    elif isinstance(expected, list):
        for x, y in zip(actual, expected, strict=True):
            check(x, y)
    elif isinstance(expected, float):
        if (not math.isfinite(actual) or not math.isfinite(expected)
                or abs(actual-expected) > 1.e-8+1.e-10*abs(expected)):
            raise ValueError('numeric drift')
    elif actual != expected:
        raise ValueError('receipt drift')


def unique(ids):
    if len(set(ids)) != len(ids):
        raise ValueError('duplicate sign')


def audit(root, keys, pins):
    # split.sample obtains its two streams from deliveries. Authenticate the
    # latter, then repeat extraction with each stream inverted before records.
    raw, tags, signs = split.sample(root, keys=keys, manifests=pins)
    offset = 0
    ids = []
    for key, info, tape, h, other in split.deliveries(root, keys=keys, manifests=pins):
        block, path = calibrate.records(info, tape, -h)
        sl = slice(offset, offset+len(block))
        np.testing.assert_array_equal(raw[sl], block)
        np.testing.assert_array_equal(tags[sl], path)
        for arm, stream in zip(fresh.ARMS, (h, other), strict=True):
            flipped = (-stream)[block['write']-1, block['receiver']] > 0
            np.testing.assert_array_equal(flipped, ~signs[arm][sl])
        ids.extend((key, int(w), int(r)) for w, r in zip(block['write'], block['receiver'],
                                                        strict=True))
        offset += len(block)
    if offset != len(tags):
        raise ValueError('selection drift')
    unique(ids)
    keep = tags[:, 1] != 0
    selected = [k for k, yes in zip(ids, keep, strict=True) if yes]
    return selected, env.settings(raw[keep]), tags[keep], {a:y[keep] for a, y in signs.items()}


def score(w, bits, record):
    if env.fingerprint(w) != record['direction'] or bits.dtype != bool or bits.shape != w.shape:
        raise ValueError('wrong weights or signs')
    if not record['active']:
        return [0., 0.]
    with ctx.workprec(ball.BITS):
        length = ball.norm(w)
        dot = ball.dot(w, bits)
        lo, hi = record['raw']
        return [ball.down((dot-hi)/length), ball.up((dot-lo)/length)]


def conditional(interval, n):
    with ctx.workprec(ball.BITS):
        t = (arb(10000).log()/2).sqrt()
        cut = t+arb(1)/1000000
        lo, hi = map(arb, interval)
        status = 'reject' if lo > cut else ('open' if hi <= cut else 'unresolved')
        rms = max(0., ball.down((lo-t)/arb(n).sqrt()))
        return dict(status=status, rms=rms)


def dump(path, obj):
    with path.open('x') as out:
        json.dump(obj, out, indent=2, allow_nan=False)
        out.write('\n')


def run(root, out, keys, pins, replication=False):
    reference = json.loads((predict.HERE/'receiver.json').read_bytes())
    learned = predict.HERE/'learned.json'
    if booking.digest(learned) != 'd0a48ef63ed2ce49d41f311232a2b9c1ce58aed65ebd75d464e6ebb0d2ea2ff6':
        raise ValueError('training drift')
    fits = json.loads(learned.read_bytes())
    if not replication:
        check(keys, fresh.RECEIVER_KEYS)
        check(pins, reference['manifests'])
    elif len(keys) != 48 or set(keys).intersection(fresh.KEYS+fresh.RECEIVER_KEYS):
        raise ValueError('invalid replication')
    unique(keys)
    out.mkdir(parents=True, exist_ok=False)
    ids, d, tags, signs = audit(root, keys, pins)
    if not replication:
        check(len(ids), reference['signs'])
    designs = {}
    weights = {}
    for arm in fresh.ARMS:
        designs[arm] = {}
        for name in env.NAMES:
            start = time.monotonic()
            rec, detail, weights[arm, name] = env.design(d, tags, name, fits[arm]['constant']['angles'])
            designs[arm][name] = rec
            (out/f'{arm}-{name}.json').write_bytes(env.encode(detail))
            print(arm, name, rec['distance_lower'], rec['distance_upper'],
                  time.monotonic()-start, flush=True)
    metadata = dict(keys=keys, manifests=pins, signs=len(ids), ids=env.digest(ids),
                    settings=env.fingerprint(tags, *(d[k] for k in env.FIELDS)),
                    training=booking.digest(learned), config=env.CONFIG,
                    configuration=env.digest(env.CONFIG), designs=designs)
    if not replication:
        metadata['proceed'] = env.proceed(designs)
    dump(out/'design.json', metadata)
    results = {}
    baseline = dict(manifests=pins, signs=len(ids), threshold=float(receiver.BOUND))
    for arm in fresh.ARMS:
        linear = receiver.comparisons(d, tags, signs[arm], fits[arm]['constant']['angles'])
        baseline[arm] = linear
        results[arm] = {}
        for name, rec in designs[arm].items():
            values = {label:score(w, signs[arm], rec[label])
                      for label, w in zip(('old', 'fw'), weights[arm, name], strict=True)}
            if replication:
                values['conditional'] = conditional(values[rec['choice']], len(ids))
            results[arm][name] = values
    if not replication:
        check(baseline, reference)
    result = dict(design_hash=booking.digest(out/'design.json'), linear=baseline,
                  scores=results, **metadata)
    dump(out/'result.json', result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--replication', type=Path, help='independently pinned keys and manifests')
    parser.add_argument('--verify', type=Path, help='compare every field on replay')
    args = parser.parse_args()
    if args.replication:
        frozen = json.loads(args.replication.read_bytes())
        run(args.root, args.out, frozen['keys'], frozen['manifests'], True)
    else:
        pins = json.loads((predict.HERE/'receiver.json').read_bytes())['manifests']
        run(args.root, args.out, fresh.RECEIVER_KEYS, pins)
    if args.verify:
        # JSON serializes tuple group keys as lists. Compare the actual files.
        check(json.loads((args.out/'result.json').read_bytes()), json.loads(args.verify.read_bytes()))
        print('All receipt fields verified.')


if __name__ == '__main__':
    main()
