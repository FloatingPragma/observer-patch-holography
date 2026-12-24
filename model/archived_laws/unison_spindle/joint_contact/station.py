"""What can a hand that never leaves its home during a reading measure?"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from .. import trial_booking as booking
from ..contact_echo import relay, routes
from . import panel, response, study


def classify(words):
    """Report one sign at each home with a local change, independent of its value."""
    old, peer = words//27, words//9 % 3
    new, other = words//3 % 3, words % 3
    if np.any(old+peer != new+other) or np.any(abs(new-other) > 1):
        raise ValueError('invalid repair')
    if np.any(old[:, :, 1:] != new[:, :, :-1]) or np.any(old[:, 1:, 0] != new[:, :-1, 2]):
        raise ValueError('broken home history')
    hit = old != new
    move = hit & ((old+peer) % 2 == 1)
    np.testing.assert_array_equal(move, hit & (new == peer) & (other == old))
    strict = hit & ~move
    np.testing.assert_array_equal(strict, abs(old-peer) == 2)
    fired = hit.any(axis=2)
    crossed = move.any(axis=2)
    stayed = fired & ~crossed
    if (np.any(strict.sum(axis=2)[stayed] != 1) or np.any(new[:, :, -1][stayed] != 1)
            or np.any(stayed[:, 1:] & stayed[:, :-1])):
        raise ValueError('unexpected stationary sign')
    # Each such sign has a different count of previous exchange reports at its home.
    home, t = np.nonzero(stayed)
    segment = crossed.cumsum(axis=1)[home, t]
    if len(set(zip(home, segment, strict=True))) != len(home):
        raise ValueError('two signs without an intervening exchange')
    fresh = stayed.copy()
    fresh[:, 1:] &= fired[:, :-1]
    return fired, stayed, fresh, int(strict.sum())


def opportunities(info, tape, available):
    """Screen the existing relay family. No sign values or fitted times enter."""
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    vertices = [set(face) for face in info['faces']]
    counts = Counter(candidates=0, enabled=0, at_sender=0, at_relay=0, both=0)
    for z in relay.candidates(c, words, flips):
        if not (all(vertices[z.A].isdisjoint(vertices[h]) for h in c.order[z.relay])
                and all(vertices[z.B].isdisjoint(vertices[h]) for h in c.order[z.gate])):
            continue
        counts['candidates'] += 1
        if not z.assignment(flips)[0]:
            continue
        counts['enabled'] += 1
        a, b = [bool(available[h, start+1:end+1].any()) for h, start, end in z.markers()]
        counts['at_sender'] += int(a)
        counts['at_relay'] += int(b)
        counts['both'] += int(a and b)
    return counts


def count(job):
    root, key = job
    path = root/key
    level = int(key[1])
    raw = (path/'manifest.json').read_bytes()
    book = json.loads(raw)
    info, tape, signs, seed = study.read(path/'joint'/'records'/key, book['joint'], level)
    if f'L{level}-{seed}' != key:
        raise ValueError('different booking')
    grid = response.reader.layout(info)
    words = sphere._codes(info).astype(int).reshape(grid.n, -1, 3)
    fired, stayed, fresh, endpoints = classify(words)
    np.testing.assert_array_equal(fired.T, signs != 0)
    # Check the entire active mask on both matched controls, including late reports.
    for arm in ('loom', 'spindle'):
        file = path/arm/'records'/key/'versions.npz'
        if booking.digest(file) != book[arm]['files'][file.name]:
            raise ValueError('different control')
        with np.load(file) as arrays:
            np.testing.assert_array_equal(fired.T, arrays['hand'][:len(signs)] != 0)
    loads = list(info['initial_loads'])
    if endpoints != 2*min(loads.count(0), loads.count(2)):
        raise ValueError('unexpected strict count')
    first = response.first(grid)[0]
    useful = fresh & (grid.port[first, None] != 1)
    summary = dict(active=int(fired.sum()), strict_endpoints=endpoints,
                   stayed=int(stayed.sum()), fresh=int(fresh.sum()), mixing=int(useful.sum()))
    candidates = opportunities(info, tape, useful) if level == 2 else {}
    return summary, candidates, sha256(raw).digest()


def run(root, study_path, workers):
    checked = json.loads(study_path.read_bytes())
    result = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for level, keys in panel.KEYS.items():
            items = list(pool.map(count, [(root, key) for key in keys]))
            digest = sha256(b''.join(d for _, _, d in items)).hexdigest()
            if digest != checked['levels'][str(level)]['manifests_sha256']:
                raise ValueError('different experiment')
            result[level] = dict(manifest=digest, homes=20*4**level, settlements=len(keys),
                                 totals={k: sum(s[k] for s, _, _ in items) for k in items[0][0]})
            if level == 2:
                result[level]['relay'] = {
                    k: dict(cases=sum(c[k] for _, c, _ in items),
                            settlements=sum(c[k] > 0 for _, c, _ in items))
                    for k in items[0][1]}
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = run(args.root, args.study, args.workers)
    args.out.write_bytes((json.dumps(result, indent=2)+'\n').encode())
