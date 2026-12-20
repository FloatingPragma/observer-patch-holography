"""Separate a travelling electric response from the two finite transfer pulses."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from itertools import product
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.stats import chi2, norm

from .. import clock_trial
from ..paired_signals import standalone
from ..registration import fresh
from . import blind, crossed, front_length, routes

GATES = (13, 32, 68, 70, 99, 257, 259, 288, 355, 420)
ARMS = ('ref', '68', '99', 'both')
NAMES = ('ref', *map(str, GATES), 'both')
TARGET = 54
START = 1
STOP = 6
RISK = .001


def generate(root, ldc, workers):
    jobs = [(name, 'front-'+name) for name in NAMES]
    jobs.extend((f'fresh-{j}', 'front-'+ARMS[j % 4], str(j)) for j in range(64))
    run_jobs(root, ldc, workers, jobs)


def run_jobs(root, ldc, workers, jobs):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(task):
        (name, *settings), arm = task
        path = root/name/arm
        path.mkdir(parents=True)
        subprocess.run(['node', (crossed.HERE/'crossed.mjs').resolve(), ldc.resolve(),
                        standalone.KERNEL, arm, *settings], check=True, cwd=path)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(simulate, product(jobs, crossed.ARMS)))


def read(path, key=crossed.KEY):
    books = {a:json.loads((path/a/'manifest.json').read_bytes()) for a in crossed.ARMS}
    return delivered(path, key, books)


def delivered(path, key, books):
    fresh.check(books, [key])
    copies = [clock_trial.read(path/a, key, books[a][key]) for a in crossed.ARMS]
    np.testing.assert_array_equal(copies[0][2] != 0, copies[1][2] != 0)
    info, tape, _ = copies[0]
    c, words, bits = routes.inputs(info, tape['lo']-tape['hi'])
    return c, words, bits, info, tape


def corners(info, c):
    faces = [set(face) for face in info['faces']]
    return np.array([sorted(faces[i] & faces[j]) for i, j in c.order])


def choose(c, words, bits, ends):
    """Use only the original transaction and comparator records."""
    codes = words[c.ends[0], :, c.slots[0]].T.astype(int).tolist()
    signs = bits.tolist()
    result, used = [], set()
    for gate, word in enumerate(codes[START]):
        if (word//27 + word//9 % 3) % 2 == 0:
            continue
        found = c.trace(codes, signs, START, gate)
        if found and found[0] == START+1 and all(len(p) == 1 for p in found[1]):
            if not used.intersection(ends[gate]):
                result.append(gate)
                used.update(ends[gate])
    return tuple(result)


def steps(ends, gates=GATES):
    graph = np.zeros((ends.max()+1,)*2)
    a, b = ends.T
    graph[a, b] = graph[b, a] = 1
    dist = shortest_path(graph, unweighted=True)
    result = 1+dist[ends[list(gates), :, None, None], ends].min(axis=(1, 3)).astype(int)
    result[np.arange(len(gates)), gates] = 0
    return result


def gains(words):
    w = words.astype(int)
    return w//3 % 3-w//27


def check_changes(c, base, words, bits, info, gates, start):
    _, old, flags, original, _ = base
    for key in ('faces', 'partners', 'ballots', 'stop_flags', 'initial_loads', 'final_loads'):
        if original[key] != info[key]:
            raise ValueError(f'changed {key}')
    target = np.zeros_like(words, dtype=int)
    flips = flags.copy()
    for gate in gates:
        sign = 1-2*int(flags[start, gate])
        flips[start, gate] ^= 1
        for j in (0, 1):
            home, slot = c.ends[j, gate], c.slots[j, gate]
            target[home, start:start+2, slot] = [sign, -sign]
            sign *= -1
    np.testing.assert_array_equal(bits, flips)
    np.testing.assert_array_equal(gains(words)-gains(old), target)


def fronts(profile, expected):
    """Check all contacts, including the pulse site. Preserve misses."""
    if (profile.ndim != 3 or profile.shape[::2] != expected.shape
            or not np.isfinite(profile).all() or profile.shape[1] <= START+expected.max()):
        raise ValueError('bad panel')
    if np.any(np.abs(profile[:, :START]) > 0):
        raise ValueError('changed before launch')
    delta = np.abs(profile[:, START:])
    before = np.arange(delta.shape[1])[None, :, None] < expected[:, None, :]
    if np.any(before & (delta != 0)):
        raise ValueError('response before its source could reach the meter')
    at = np.take_along_axis(delta, expected[:, None, :], axis=1)[:, 0]
    counts = {}
    for d in range(expected.max()+1):
        a = at[expected == d]
        counts[int(d)] = [len(a), int((a > 0).sum()), int((a > 1.e-12).sum())]
    panel = delta[:, :, GATES]
    seen = (panel > 0).any(axis=1)
    actual = np.where(seen, (panel > 0).argmax(axis=1), -1)
    return dict(by_delay=counts, first=actual.tolist(), at_bound=at[:, GATES].tolist())


def two_meters(c, ends, tape):
    if c.order[TARGET] != (42, 45):
        raise ValueError('changed receiver')
    return (tape['close'][:, c.index[TARGET]], tape['rate'][:, ends[TARGET]])


def calibrate(root):
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())
    for arm in crossed.ARMS:
        book = json.loads((root/'ref'/arm/'manifest.json').read_bytes())
        if book[crossed.KEY]['files'] != ref['original'][arm]:
            raise ValueError('wrong original preparation')
    base = read(root/'ref')
    c, words, bits, info, original = base
    ends = corners(info, c)
    if choose(c, words, bits, ends) != GATES:
        raise ValueError('different pulse sites')
    dist = steps(ends)
    a, b = dist[[GATES.index(68), GATES.index(99)]]
    if np.flatnonzero((a == b) & (a+b == a[99]))[0] != TARGET:
        raise ValueError('different midpoint')
    profiles, stations = {}, {}
    samples, history = {}, {}
    for name in NAMES:
        grid, w, flags, log, tape = base if name == 'ref' else read(root/name)
        gates = (68, 99) if name == 'both' else (() if name == 'ref' else (int(name),))
        check_changes(grid, base, w, flags, log, gates, START)
        np.testing.assert_array_equal(w[[42, 45]], words[[42, 45]])
        if name in ARMS:
            samples[name] = two_meters(c, ends, tape)
            history[name] = w
        if name.isdecimal():
            profiles[name] = (tape['close']-original['close'])[:, c.index]
            stations[name] = c.order[int(name)]
    left, right = history['68'] != words, history['99'] != words
    if np.any(left.any(axis=(1, 2)) & right.any(axis=(1, 2))):
        raise ValueError('shared transaction origin')
    np.testing.assert_array_equal(history['both'], np.where(left, history['68'], history['99']))
    readings = fronts(np.array(list(profiles.values())), dist)
    return dict(stations=stations, predicted=dist[:, GATES].tolist(), **readings), samples, history


def contrast(values):
    original, first, second, both = values
    return (both-second)-(first-original)


def score(profiles, measurements):
    """Use a fixed template and only independent errors from fresh probes."""
    template = contrast(profiles)
    difference = contrast(measurements)
    se = np.sqrt(12/16)
    early = difference[:STOP]/se
    result = dict(early_chi2=float((early**2).sum()), df=early.size,
                  early_tail=float(chi2.sf((early**2).sum(), early.size)))
    size = float(np.linalg.norm(template[STOP:]))
    if size == 0:
        return dict(norm=size, **result)
    signal = float((template[STOP:]*difference[STOP:]).sum())/size
    radius = norm.isf(RISK/2)*se
    return dict(norm=size, z=signal/se, gain=signal/size,
                interval=[(signal-radius)/size, (signal+radius)/size], **result)


def audit(root):
    table, profiles, history = calibrate(root)
    idx = [GATES.index(k) for k in front_length.STATIONS]
    lengths = front_length.check(np.array(table['first'])[np.ix_(idx, idx)])
    totals = {name:[np.zeros_like(p) for p in profiles[name]] for name in ARMS}
    digest = sha256()
    for name in (*NAMES, *(f'fresh-{j}' for j in range(64))):
        for h in blind.manifest(root/name).values():
            digest.update(bytes.fromhex(h))
    for j in range(64):
        name = ARMS[j % 4]
        c, words, _, info, tape = read(root/f'fresh-{j}')
        np.testing.assert_array_equal(words, history[name])
        for total, data in zip(totals[name], two_meters(c, corners(info, c), tape), strict=True):
            total += data
    tests = {}
    for j, meter in enumerate(('electric', 'loop')):
        tests[meter] = score([profiles[a][j] for a in ARMS], [totals[a][j]/16 for a in ARMS])
    return dict(key=crossed.KEY, kernel=standalone.KERNEL, receivers=[0, 319],
                manifests_sha256=digest.hexdigest(), contacts=table, squared_lengths=lengths,
                risk_per_test=RISK, midpoint=tests)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.generate:
        generate(args.root, args.generate, args.workers)
    body = json.dumps(audit(args.root), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
