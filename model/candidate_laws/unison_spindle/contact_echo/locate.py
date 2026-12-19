"""Identify anonymous contacts by first response alone in paired controlled recordings."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import blind, crossed, front

BOOK = json.loads((crossed.HERE/'locate.json').read_bytes())
EXTRA = (86, 8, 82)
SOURCES = front.GATES+EXTRA


def generate(root, ldc, workers):
    jobs = [(f'{group}-{gate}', 'loc-'+'-'.join(map(str, setting)))
            for group, items in BOOK.items() for gate, setting in items.items()]
    front.run_jobs(root, ldc, workers, jobs)


def windows(original, changed, t):
    """Align meter columns by address only when assembling the comparisons."""
    delta = np.abs(changed-original)
    if (delta.shape[1] != 480 or len(delta) < t+13 or not np.isfinite(delta).all()
            or np.any(delta[:t] != 0)):
        raise ValueError('incomplete or inconsistent controlled record')
    return delta[t:t+13]


def labels(panel, threshold=0.):
    over = panel > threshold
    return np.where(over.any(axis=1), over.argmax(axis=1), 13).T


def decode(calibration, held):
    """Return one index, -1 if unseen or -2 for a tied response."""
    book = {}
    for j, row in enumerate(calibration):
        key = tuple(row)
        book[key] = -2 if key in book else j
    return np.array([book.get(tuple(row), -1) for row in held])


def comparison(calibration, held):
    order = np.random.default_rng(12813).permutation(len(held))
    result = decode(calibration, held[order])
    return dict(correct=int((result == order).sum()), ties=int((result == -2).sum()),
                unseen=int((result == -1).sum()), wrong=int(((result >= 0) & (result != order)).sum()))


def extra_controls(base, initial):
    """Select additional pulses from the original history, without their electric responses."""
    c, words, bits, info, _ = base
    codes = words[c.ends[0], :, c.slots[0]].T.astype(int)
    odd = (codes//27+codes//9 % 3) % 2
    table = codes.tolist()
    signs = bits.tolist()
    candidates = {}
    for t in range(1, len(bits)-12):
        for gate in np.flatnonzero(odd[t]).tolist():
            if gate not in candidates:
                found = c.trace(table, signs, t, gate)
                if found and found[0] == t+1 and all(len(p) == 1 for p in found[1]):
                    candidates[gate] = t
    gates = sorted(candidates)
    # The measured vectors are in meter order. Convert them to contact order.
    earlier = initial[c.index]
    a, b = np.where(np.triu(np.all(earlier[:, None, :] == earlier, axis=2), 1))
    candidates_steps = front.steps(front.corners(info, c), gates)
    resolved = candidates_steps[:, a] != candidates_steps[:, b]
    if (not len(a) or resolved.all(axis=1).any()
            or any((resolved[i] | resolved[j]).all() for i, j in combinations(range(len(gates)), 2))):
        raise ValueError('check smaller additions')
    left = np.ones(len(a), bool)
    selected, counts = [], []
    while left.any():
        i = resolved[:, left].sum(axis=1).argmax()
        gate = gates[i]
        t = candidates[gate]
        if not (resolved[i] & left).any():
            raise ValueError('undistinguished contacts')
        selected.append(gate)
        counts.append(int((resolved[i] & left).sum()))
        left &= ~resolved[i]
        if BOOK['extra'][str(gate)] != [4286093, t, c.index[gate], bits[t, gate]]:
            raise ValueError('different pulse')
    if tuple(selected) != EXTRA:
        raise ValueError('wrong extension')
    return dict(contacts=len(gates), tied_pairs=len(a), resolved=counts)


def earlier_records(path):
    ref = json.loads((crossed.HERE/'relay.json').read_bytes())['manifests']['part0']
    if blind.manifest(path) != ref:
        raise ValueError('wrong comparison panel')
    return {arm:json.loads((path/arm/'manifest.json').read_bytes()) for arm in crossed.ARMS}


def audit(root, shared, relay):
    base = front.read(shared/'ref')
    original = base[-1]['close']
    calibration = []
    digest = sha256()

    def include(p):
        for h in blind.manifest(p).values():
            digest.update(bytes.fromhex(h))

    include(shared/'ref')
    for g in front.GATES:
        path = shared/str(g)
        include(path)
        c, words, bits, info, tape = front.read(path)
        front.check_changes(c, base, words, bits, info, (g,), 1)
        calibration.append(windows(original, tape['close'], 1))
    first = labels(np.array(calibration))
    result = extra_controls(base, first)
    result['initial_classes'] = len(np.unique(first, axis=0))
    earlier = relay/'part0'
    books = earlier_records(earlier)
    held = []
    for group, gates, samples in [('extra', EXTRA, calibration), ('test', SOURCES, held)]:
        for gate in gates:
            seed, start, edge, sign = BOOK[group][str(gate)]
            key = f'L2-{seed}'
            before = (base if group == 'extra' else front.delivered(
                earlier, key, {arm:{key:book[key]} for arm, book in books.items()}))
            path = root/f'{group}-{gate}'
            include(path)
            c, words, bits, info, tape = front.read(path, key)
            loc = np.flatnonzero(c.index == edge).item()
            if c.order[loc] != base[0].order[gate] or before[2][start, loc] != sign:
                raise ValueError('wrong source')
            front.check_changes(c, before, words, bits, info, (loc,), start)
            samples.append(windows(before[-1]['close'], tape['close'], start))

    train, test = map(np.array, (calibration, held))
    result['receivers'] = [0, 319]
    result['manifests_sha256'] = digest.hexdigest()
    result['thresholds'] = {str(t):comparison(labels(train, t), labels(test, t))
                            for t in (0., 1.e-12, 1.e-9, 1.e-6)}
    result['shifted'] = comparison(labels(train), np.roll(labels(test), 1, axis=1))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('shared', type=Path)
    parser.add_argument('relay', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.generate:
        generate(args.root, args.generate, args.workers)
    body = json.dumps(audit(args.root, args.shared, args.relay), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
