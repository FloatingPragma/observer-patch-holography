"""Do held loop and closing readings change beyond every altered transaction?"""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from ...unison_loom import reader
from . import blind, crossed

END = 35
RISK = .0001


def regions(info, histories):
    """Include a meter only when every owner survives the exclusion."""
    grid = reader.layout(info)
    words = np.array([w[:, :END] for w in histories])
    if words.shape != (4, 320, END, 3):
        raise ValueError('incomplete outward histories')
    changed = (words != words[0]).any(axis=(0, 2, 3))
    if changed[78] or not changed[7]:
        raise ValueError('unexpected station history')
    corners = np.asarray(info['faces'])
    stops = {}
    for step in range(4):
        seen = np.zeros(grid.corners, bool)
        seen[corners[changed]] = True
        safe = np.r_[np.repeat(~seen, 4), ~changed[grid.pair].any(axis=1)]
        if step == 0:
            at = np.zeros_like(safe)
            at[:4*grid.corners].reshape(-1, 4)[corners[78]] = True
            at[4*grid.corners:] = (grid.pair == 78).any(axis=1)
            stops['local'] = at & safe
        stops[str(step)] = safe
        changed |= changed[np.asarray(info['neighbors'])].any(axis=1)
    return stops


def meters(tape):
    return np.column_stack((tape['rate'][:END].reshape(END, -1), tape['close'][:END]))


def estimate(template, measured, n, mask):
    """Project a fresh difference of means onto a fixed paired contrast."""
    d = template[:, mask]
    size = np.linalg.norm(d)
    if size < 1.e-8:
        return None
    gain = (d*measured[:, mask]).sum()/size**2
    radius = norm.isf(RISK/2)*np.sqrt(3*sum(1/k for k in n))/size
    return dict(norm=size, gain=gain, interval=[gain-radius, gain+radius])


def audit(root, base):
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())
    field = json.loads((crossed.HERE/'blind.json').read_bytes())
    profiles, histories = [], []
    for bits in blind.BITS:
        name = bits+'00'
        if blind.manifest(base/name) != ref['manifests'][name]:
            raise ValueError('different controlled inputs')
        words, _, info, tape = crossed.read(base, name)
        profiles.append(meters(tape))
        histories.append(words)
    masks = regions(info, histories)
    n = np.zeros(4, int)
    total = np.zeros_like(profiles)
    receipts = sha256()
    for i in range(128):
        folder = root/str(i)
        for digest in blind.manifest(folder).values():
            receipts.update(bytes.fromhex(digest))
        if i >= 64:
            continue
        _, name = blind.preparation(i)
        j = int(name[:2], 2)
        words, _, _, tape = crossed.read(root, name, repeat=str(i))
        np.testing.assert_array_equal(words, histories[j])
        n[j] += 1
        total[j] += meters(tape)
    if receipts.hexdigest() != field['manifests_sha256'] or not n.all():
        raise ValueError('different or incomplete panel')
    means = total/n[:, None, None]
    results = {}
    for key, mask in masks.items():
        loops = int(mask[:-480].sum()//4)
        scores = []
        for i, j in ((0, 2), (1, 3), (0, 1), (2, 3)):
            scores.append(estimate(profiles[j]-profiles[i], means[j]-means[i], n[[i, j]], mask))
        results[key] = dict(corners=loops, closes=int(mask[-480:].sum()), signals=scores)
    return dict(manifests_sha256=receipts.hexdigest(), counts=n.tolist(), regions=results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('base', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    body = json.dumps(audit(args.root, args.base), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
