"""Identify the contact from its two-source interaction on one repeated preparation."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import blind, crossed, front


def identify(reference, held):
    """Match the electric response only. No addresses, assignments or common polarity."""
    if (reference.shape != held.shape or reference.ndim != 2 or not np.isfinite(held).all()
            or not np.isfinite(reference).all()):
        raise ValueError('bad templates')
    error = np.array([np.minimum(((reference-x)**2).sum(axis=1),
                                 ((reference+x)**2).sum(axis=1)) for x in held])
    best = error.min(axis=1, keepdims=True)
    under = error == best
    picked = np.where(under.sum(axis=1) == 1, error.argmin(axis=1), -1)
    # The better sign is at least as likely as the true signed template.
    keep = error-best <= 2*(12/16)*np.log(46_080_000)
    return picked, keep


def performance(reference, held, full=False):
    key = np.random.default_rng(12813).permutation(len(held))
    result, keep = identify(reference, held[key])
    out = dict(correct=int((result == key).sum()), ties=int((result == -1).sum()),
               wrong=int(((result != key) & (result != -1)).sum()))
    if full:
        sizes = keep.sum(axis=1)
        out.update(retained=int(keep[np.arange(len(key)), key].sum()),
                   singletons=int((sizes == 1).sum()), median_size=float(np.median(sizes)),
                   largest_size=int(sizes.max()))
    return out


def evaluate(templates, observations):
    """Four settings in the same order, 16 repetitions per setting."""
    if observations.shape != (16, 4, 91, 480) or templates.shape != observations.shape[1:]:
        raise ValueError('wrong experiment')
    mean = observations.mean(axis=0)
    reference = front.contrast(templates).T
    test = front.contrast(mean).T
    shifted = front.contrast(np.roll(mean, 1, axis=0)).T
    split = front.contrast((observations[:8].mean(axis=0)-observations[8:].mean(axis=0))/2).T
    return {stop:{k:performance(reference[:, :stop], v[:, :stop], k == 'matched' and stop == 91)
                  for k, v in [('matched', test), ('rotated', shifted), ('split', split)]}
            for stop in (6, 46, 91)}


def noise(draw, first):
    """Check the provenance separately. None of these draws enters the classifier."""
    for _ in range(91):
        if first:
            draw.normal(size=960)
        yield np.r_[draw.normal(size=648), draw.normal(size=480)]/np.sqrt(1/3)


def reports(data):
    return np.column_stack((data['rate'].reshape(91, 648), data['close']))


def bank(root, base, offset):
    """Verify every delivery and check the input draws outside the matcher."""
    controls = [front.read(base/name) for name in front.ARMS]
    original = np.random.default_rng(4286093)
    original.integers(7, size=320)
    original.permutation(320)
    initial = np.stack(list(noise(original, True)))
    closes, loops = [], []
    for i in range(offset, offset+64):
        _, words, _, _, sample = front.read(root/f'fresh-{i}')
        _, history, _, _, paired = controls[i % 4]
        np.testing.assert_array_equal(words, history)
        for k in ('lo', 'hi'):
            np.testing.assert_array_equal(sample[k], paired[k])
        fresh = np.stack(list(noise(np.random.default_rng([4286093, 939, i]), False)))
        gap = (reports(sample)-reports(paired))-(fresh-initial)
        np.testing.assert_allclose(gap, 0., rtol=0., atol=1.e-13)
        closes.append(sample['close'])
        loops.append(sample['rate'])
    templates = np.stack([c[-1]['close'] for c in controls])
    return templates, np.reshape(closes, (16, 4, 91, 480)), np.reshape(loops, (16, 4, 91, 162, 4))


def manifests(root, offset):
    digest = sha256()
    names = list(front.NAMES) if offset == 0 else []
    for name in names+[f'fresh-{j}' for j in range(offset, offset+64)]:
        for h in blind.manifest(root/name).values():
            digest.update(bytes.fromhex(h))
    return digest.hexdigest()


def audit(root):
    ref = json.loads((crossed.HERE/'front.json').read_bytes())
    digest = manifests(root, 0)
    if digest != ref['manifests_sha256']:
        raise ValueError('changed experiment')
    templates, closes, _ = bank(root, root, 0)
    return dict(manifests_sha256=digest, prefixes=evaluate(templates, closes))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    body = json.dumps(audit(args.root), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
