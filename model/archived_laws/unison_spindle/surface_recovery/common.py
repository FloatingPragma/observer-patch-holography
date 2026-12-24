"""Check the frozen calibrations on new paired settlements and compare one shared report."""

import numpy as np

from ...chime import sphere
from ..registration import split
from . import collect

KEYS = [f'L2-{k}' for k in range(4962093, 5010093, 1000)]
MANIFESTS = dict(spindle='0f3f544ee6a6bb318c7700f25dd20ad015a34e218e64546166ff1fce121a46f9',
                 loom='3acf125422833006fc14a18709c6dedbebb2493789b39f70ca32e64776924ccc')


def read(root):
    panels = [[], []]
    streams = dict(spindle=[], loom=[], changes=[])
    for _, info, tape, spindle, loom in split.deliveries(root, keys=KEYS, manifests=MANIFESTS):
        words = sphere._codes(info).reshape(320, -1, 3).astype(int)
        changes = words//3 % 3-words//27
        # Encode a report's three changes injectively, in local appointment order.
        streams['changes'].append(changes@np.array([9, 3, 1]))
        streams['spindle'].append(spindle.T)
        streams['loom'].append(loom.T)
        for bank, panel in enumerate(panels):
            panel.append(collect.opening(info, tape, spindle, loom, collect.schedule(bank)))
    names = ('slots', 'swaps', 'pulses', 'answers')
    settings = [dict(zip(names, map(np.stack, zip(*rows, strict=True)), strict=True))
                for rows in panels]
    return settings, streams


def labels(data, length):
    """Match complete strings and preserve termination at a shorter length."""
    return [v[:length].tobytes() for v in data]


def candidates(left, right, maps):
    # The only comparison for a column is its single offered string.
    codes = {word: i for i, word in enumerate(left+right)}
    a = np.array([codes[word] for word in left])
    b = np.array([codes[word] for word in right])
    return b[maps] == a


def results(readings, maps, left, right):
    matched = {}
    mismatched = []
    for length in (1, 2, 4, 8, None):
        counts = []
        strings = [labels(row, length) for row in readings]
        for j, current in enumerate(strings):
            one = [current[k] for k in left]
            two = [current[k] for k in right]
            hits = candidates(one, two, maps)
            totals = hits.sum(axis=0)
            if np.any(totals == 0):
                raise ValueError('lost a common reading')
            counts.append(int((totals == 1).sum()))
            if length == 8:
                other = strings[(j+1) % len(strings)]
                mismatched.append(candidates(one, [other[k] for k in right], maps))
        matched[str(length or 'full')] = dict(unique=sum(counts),
                                              fewest=min(counts), most=max(counts))
    # Disclose the key only to distinguish accidental hits on the shifted control.
    truth = right.argsort()[left]
    correct, = np.flatnonzero((maps == truth).all(axis=1))
    hits = np.concatenate(mismatched, axis=1)
    n = hits.sum(axis=0)
    shifted = dict(missing=int((n == 0).sum()), ambiguous=int((n > 1).sum()),
                   right_map=int(((n == 1) & hits[correct]).sum()),
                   wrong_map=int(((n == 1) & ~hits[correct]).sum()))
    return dict(shared=matched, different=shifted)


def check(streams, choices, all_maps):
    left, right = [collect.schedule(k)[-1] for k in (0, 1)]
    # Allow a common changes table only after checking identical surviving sets.
    for key in ('retained', 'free_basis'):
        np.testing.assert_array_equal(choices['spindle', key], choices['loom', key])
    groups = dict(surface=all_maps, free_basis=choices['spindle', 'free_basis'],
                  retained=choices['spindle', 'retained'])
    tests = {name: {rule: results(data, maps, left, right) for rule, maps in groups.items()}
             for name, data in streams.items()}
    return dict(manifests=MANIFESTS, starts=len(KEYS), homes_per_start=len(left), tests=tests)
