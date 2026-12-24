"""Audit fresh detector errors and test the order against arbitrary shifted mixtures."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from ...unison_loom import reader
from .. import clock_trial, trial_booking as booking
from . import blind, crossed


def noise(repeat, length):
    """Provenance check only. Return both detector draws in acquisition order."""
    if repeat is None:
        rng = np.random.default_rng(4286093)
        rng.integers(7, size=320)
        rng.permutation(320)
        raw = rng.normal(size=(length, 960+648+480))[:, 960:]
    else:
        rng = np.random.default_rng([4286093, 929, repeat])
        raw = rng.normal(size=(length, 648+480))
    return dict(rate=raw[:, :648].reshape(length, 162, 4), close=raw[:, 648:])


def local(info, tape, home, end):
    grid = reader.layout(info)
    edges = [i for i, pair in enumerate(grid.pair) if home in pair]
    return np.hstack([tape['rate'][:end, corner] for corner in info['faces'][home]]
                     + [tape['close'][:end, edges]])


def compare(profiles, ids, observed, lag):
    """Each shifted profile may enter with arbitrary weight on each repeat."""
    if lag not in (-1, 1) or profiles.shape != (4, observed.shape[1]+1, 15):
        raise ValueError('timing control')
    delta = profiles-profiles[0]

    def center(a):
        return (a-a.mean(axis=1, keepdims=True)).reshape(len(a), -1)

    direct = center(delta[ids, :-1])
    direct -= direct.mean(axis=0)
    delayed = delta[1:, 1:] if lag < 0 else np.pad(delta[1:, :-2], ((0, 0), (1, 0), (0, 0)))
    basis = center(delayed)
    projection = np.linalg.lstsq(basis.T, direct.T, rcond=None)[0]
    r = direct-projection.T@basis
    length = np.linalg.norm(r)
    if length < 1.e-9:
        return None
    np.testing.assert_allclose(r@basis.T, 0., atol=1e-8)
    np.testing.assert_allclose(r.sum(axis=0), 0., atol=1e-8)
    np.testing.assert_allclose((r*direct).sum(), length**2, atol=1e-8)
    gain = (r*center(observed)).sum()/length**2
    radius = norm.isf(blind.RISK/2)*np.sqrt(3)/length
    return dict(norm=length, estimate=gain, interval=[gain-radius, gain+radius])


def read(base):
    path = base/'loom'
    entry = json.loads((path/'manifest.json').read_bytes())[crossed.KEY]
    info, tape, _ = clock_trial.read(path, crossed.KEY, entry)
    return info, tape


def audit(root, base, result):
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())
    original = {}
    for pattern in crossed.PATTERNS:
        folder = base/pattern
        if blind.manifest(folder) != ref['manifests'][pattern]:
            raise ValueError('wrong detector reference')
        info, tape = read(folder)
        original[pattern] = tape
    baseline = noise(None, info['passes'])
    cases = {k:[] for k in blind.TESTS}
    receipts = sha256()
    for i in range(128):
        folder = root/str(i)
        for arm in crossed.ARMS:
            receipts.update(bytes.fromhex(booking.digest(folder/arm/'manifest.json')))
        info, tape = read(folder)
        setting = ''.join(str(int(tape['lo'][t, e] > tape['hi'][t, e])) for t, e in crossed.SITES)
        trial, expected = blind.preparation(i)
        if expected != setting:
            raise ValueError('wrong setting')
        old = original[setting]
        for col in ('lo', 'hi'):
            np.testing.assert_array_equal(tape[col], old[col])
        for col, fresh in noise(i, info['passes']).items():
            np.testing.assert_allclose(tape[col]-old[col], np.sqrt(3)*(fresh-baseline[col]),
                                       rtol=0., atol=1e-10)
        home, cuts = blind.TESTS[trial]
        bits = setting[:2] if trial == 'out' else setting[2:]
        cases[trial].append((bits, local(info, tape, home, max(cuts))))
    if receipts.hexdigest() != result['manifests_sha256']:
        raise ValueError('different repeats')

    tests = {}
    for trial, rows in cases.items():
        labels, values = zip(*rows, strict=True)
        ids = np.array([int(bits, 2) for bits in labels])
        home, cuts = blind.TESTS[trial]
        end = max(cuts)
        names = [s+'00' if trial == 'out' else '11'+s for s in blind.BITS]
        table = np.array([local(info, original[name], home, end+1) for name in names])
        # Audit only. Reconstruct the four means from the independently
        # replayed draw stream, using linear discriminants to check each vote.
        mu = table-np.sqrt(3)*local(info, baseline, home, end+1)
        for stop in cuts:
            x = np.array(values)[:, :stop].reshape(len(ids), -1)
            y = mu[:, :stop].reshape(4, -1)
            scores = x@y.T-.5*(y*y).sum(axis=1)
            codes = scores.argmax(axis=1)
            stats = result['tests'][f'{trial}_{stop}']
            for name, mask in [('first', 2), ('second', 1), ('both', 3)]:
                if int(((codes ^ ids) & mask == 0).sum()) != stats[name]['correct']:
                    raise ValueError('different decoder result')
        if trial != 'blank':
            tests[trial] = {str(k):compare(table, ids, np.array(values), k) for k in (-1, 1)}
    return dict(manifests_sha256=receipts.hexdigest(), comparisons=tests)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('base', type=Path)
    parser.add_argument('result', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    body = json.dumps(audit(args.root, args.base, json.loads(args.result.read_bytes())),
                      indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
