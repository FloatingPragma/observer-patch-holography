"""Identify two choices from a local prefix on repeated controlled preparations."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from ...chime import ports
from ...unison_loom import connection, reader
from .. import trial_booking as booking
from ..paired_signals import choice
from . import crossed

BITS = ('00', '01', '10', '11')
TESTS = {'out':(78, (27, 35)), 'back':(7, (38, 52)), 'blank':(7, (52,))}
RISK = .0025


def preparation(index):
    rng = np.random.default_rng([4286093, 919, index])
    pair = ''.join(map(str, rng.integers(2, size=2)))
    if index < 64:
        return 'out', pair+'00'
    return ('back', '11'+pair) if index < 96 else ('blank', '00'+pair)


def measured(info, tape, home, end):
    """Only the incident loop and close readings in the receiver's prefix."""
    edges = np.flatnonzero((reader.layout(info).pair == home).any(axis=1))
    loops = tape['rate'][:end, info['faces'][home]].reshape(end, 12)
    return np.column_stack((loops, tape['close'][:end, edges]))


def expected(info, opening, words, home, end):
    """Calibrate using a completed preparation. No call with a test record."""
    grid = reader.layout(info)
    corners = info['faces'][home]
    edges = np.flatnonzero((grid.pair == home).any(axis=1))
    link = reader.pulses(ports.H[grid.port], np.sqrt(reader.S)*opening/2)
    electric = np.zeros_like(link)
    result = []
    for gain in choice.gains(grid, words[:, :end]):
        loops, gradient = reader.loops_and_gradient(grid, link)
        electric += gain[:, None, None]*reader.Y-reader.H*gradient
        link = link@reader.drift(electric)
        result.append(np.r_[loops[corners].ravel(), connection.central(electric)[edges]])
    return np.array(result)


def calibration(base, ref):
    """Require the original control files and check every paired difference."""
    tables = {}
    for trial, patterns in [('out', [x+'00' for x in BITS]), ('back', ['11'+y for y in BITS])]:
        home, (_, end) = TESTS[trial]
        means = []
        for pattern in patterns:
            if manifest(base/pattern) != ref['manifests'][pattern]:
                raise ValueError('different calibration')
            words, _, info, tape = crossed.read(base, pattern)
            mu = expected(info, tape['lo'][0]-tape['hi'][0], words, home, end)
            error = measured(info, tape, home, end)-mu
            if means:
                np.testing.assert_allclose(error, baseline, atol=1e-8, rtol=0.)
            else:
                baseline = error
            means.append(mu)
        tables[trial] = np.array(means)
    tables['blank'] = tables['back']
    return tables


def decode(values, table):
    """No launch or relay label, control index or later measurement."""
    if values.ndim != 2 or values.shape[1] != 15 or table.shape != (4, *values.shape):
        raise ValueError('wrong receiver window')
    if not np.isfinite(values).all() or not np.isfinite(table).all():
        raise ValueError('nonfinite reading')
    error = ((values[None]-table)**2).sum(axis=(1, 2))
    return BITS[np.argmin(error)]


def manifest(path):
    return {arm:booking.digest(path/arm/'manifest.json') for arm in crossed.ARMS}


def evidence(success, p):
    count = int(sum(success))
    value = binomtest(count, len(success), p, alternative='greater').pvalue
    return dict(correct=count, total=len(success), chance=p, tail=float(value))


def summarize(pairs):
    return dict(first=evidence([a[0] == b[0] for a, b in pairs], .5),
                second=evidence([a[1] == b[1] for a, b in pairs], .5),
                both=evidence([a == b for a, b in pairs], .25))


def audit(root, base):
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())
    tables = calibration(base, ref)
    cases = {f'{trial}_{end}':[] for trial, (_, cuts) in TESTS.items() for end in cuts}
    receipts = sha256()
    for i in range(128):
        trial, pattern = preparation(i)
        home, cuts = TESTS[trial]
        words, _, info, tape = crossed.read(root, pattern, repeat=str(i))
        if info['records_sha256'] != ref['transactions'][pattern]:
            raise ValueError('different transactions')
        crossed.check_inputs(pattern, words)
        for end in cuts:
            prediction = decode(measured(info, tape, home, end), tables[trial][:, :end])
            truth = pattern[:2] if trial == 'out' else pattern[2:]
            cases[f'{trial}_{end}'].append((prediction, truth))
        for digest in manifest(root/str(i)).values():
            receipts.update(bytes.fromhex(digest))
    return dict(key=crossed.KEY, kernel=ref['kernel'], receivers=ref['receivers'],
                manifests_sha256=receipts.hexdigest(), risk_per_test=RISK,
                tests={name:summarize(values) for name, values in cases.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('base', type=Path, help='the 16 controlled preparations')
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.generate:
        crossed.generate(args.root, args.generate, args.workers,
                         repeats={str(i):preparation(i)[1] for i in range(128)})
    body = json.dumps(audit(args.root, args.base), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
