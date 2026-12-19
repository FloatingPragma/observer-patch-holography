"""Two incoming reset ages at one recorded reciprocal exchange."""
import argparse
import json
from pathlib import Path

import numpy as np

from ...unison_loom import reader
from .. import clock, clock_trial as trial
from . import calibrate, fresh, hold, terminal


def panel(info, tape, spindle, loom):
    """Match both directions to a second reading of every transport and reset."""
    pair, counts = hold.panel(info, tape, reciprocal=True)
    mask = spindle[:clock.STOP] != 0
    np.testing.assert_array_equal(mask, loom[:clock.STOP] != 0)
    controls = tape['lo'][:clock.STOP]-tape['hi'][:clock.STOP]
    d = clock.design(info, controls, mask.astype(int), native=True)
    origin, tags = trial.routes(info, reader.layout(info), d, mask)
    select = ((d['age'] == 1) & (tags[:, 1] == 0) & (tags[:, 2] >= 2)
              & (d['write'] <= terminal.WIDTH))
    train = d[select]
    counts['train'] = len(train)

    index = np.full(mask.shape, -1, dtype=int)
    index[d['write']-1, d['receiver']] = np.arange(len(d))
    ids = index[pair['write']-1, pair['end']]
    if np.any(ids < 0) or len(np.unique(ids)) != ids.size or select[ids].any():
        raise ValueError('missing or reused sign')
    np.testing.assert_array_equal(pair['home'], origin[ids])
    np.testing.assert_array_equal(pair['home'], pair['end'][:, ::-1])
    np.testing.assert_array_equal(pair['write'][:, 0], pair['write'][:, 1])
    np.testing.assert_array_equal(d['age'][ids], 1+pair['idle'])
    np.testing.assert_array_equal(tags[ids, 0], 1+pair['idle'][:, ::-1])
    np.testing.assert_array_equal(tags[ids, 1], pair['charge'])
    if not np.all(tags[ids, 2] == 1):
        raise ValueError('another crossing')
    a, b, u, v, c = pair['terms'].reshape(-1, 5).T
    direct = np.column_stack([a, b+u, v, c])
    checked = d[ids.ravel()]
    other = np.column_stack([checked['poly'][:, :3], checked['high']])
    np.testing.assert_allclose(direct, other, atol=1.e-7, rtol=0.)
    counts['max_error'] = float(abs(direct-other).max(initial=0.))

    def extract(rows, address):
        bits = [x[rows['write']-1, rows[address]]
                for x in (spindle, loom)]
        if not np.all(np.abs(bits) == 1):
            raise ValueError('incomplete paired answers')
        return np.stack(bits, axis=-1) > 0

    return train, pair, extract(train, 'receiver'), extract(pair, 'end'), counts


def sample(root, group):
    rows, counts = [], {}
    for key, info, tape, h, alt in hold.deliveries(root, group):
        *data, counts[key] = panel(info, tape, h, alt)
        rows.append(data)
    return (*map(np.concatenate, zip(*rows, strict=True)), counts)


def collect(parts):
    train, pairs, unit_signs, signs, cases = zip(*parts, strict=True)
    data, pairs, unit_signs, signs = map(np.concatenate, (train, pairs, unit_signs, signs))
    records = {k:v for batch in cases for k, v in batch.items()}
    if len(records) != sum(map(len, cases)):
        raise ValueError('duplicated preparation')
    counts = {k:sum(r[k] for r in records.values()) for k in next(iter(records.values()))
              if k != 'max_error'}
    counts.update(settlements=len(records), max_error=max(r['max_error'] for r in records.values()))
    fitted = {}
    for j, arm in enumerate(fresh.ARMS):
        rows = data.copy()
        rows['plus'] = unit_signs[:, j]
        fitted[arm] = calibrate.fit(rows)
    return pairs, signs, counts, fitted


def groups(pairs):
    yield 'both', np.ones(len(pairs), bool)
    yield 'vacancy', pairs['charge'][:, 0] == -1
    yield 'double', pairs['charge'][:, 0] == 1


def run(description, compare, *, subset=False):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path)
    parser.add_argument('earlier', type=Path)
    args = parser.parse_args()
    samples = [sample(args.first, 'first'), sample(args.second, 'second'),
               sample(args.earlier, 'earlier')]
    if subset:
        result = compare(*collect(samples), subset=collect(samples[:2]))
    else:
        result = compare(*collect(samples))
    print(json.dumps(result, indent=2, allow_nan=False))
