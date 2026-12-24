"""Recheck the three receivers on both laws before using their common fields."""

import json
from pathlib import Path

import numpy as np

from ...unison import observer
from .. import clock_trial, trial_booking
from ..field_return import panel as registry
from ..local_exposure import panel
from ..paired_signals import standalone
from ..registration import fresh


def returns(root):
    """Use the original eight manifest pins and the order in each block."""
    saved = json.loads(Path(registry.__file__).with_name('study.json').read_bytes())
    if saved['kernel'] != standalone.KERNEL:
        raise ValueError('wrong Collider')
    for group, keys in registry.GROUPS.items():
        folder = root/group
        books = {}
        for arm in fresh.ARMS:
            path = folder/arm/'manifest.json'
            if trial_booking.digest(path) != saved['manifests'][group][arm]:
                raise ValueError('return manifest')
            books[arm] = json.loads(path.read_bytes())
        fresh.check(books, keys)
        for i, key in enumerate(keys):
            sample = ('selection' if i % 8 == 0 else
                      'confirmation' if i % 8 < 4 else 'replication')
            yield sample, folder, key, {a: books[a][key] for a in fresh.ARMS}


def exposures(local, repeats):
    for repeat, root in enumerate((local, repeats)):
        for key, pin in panel.pins(bool(repeat)).items():
            entry = json.loads((root/key/'manifest.json').read_bytes())
            if (panel.digest(entry) != pin or entry['ldc'] != standalone.KERNEL
                    or entry['key'] != key):
                raise ValueError('exposure manifest')
            books = {a: entry[a] for a in fresh.ARMS}
            fresh.check({a: {key: v} for a, v in books.items()}, [key])
            yield 'repeat' if repeat else 'initial', root/key, key, books


def delivered(folder, key, books):
    copies = []
    receipts = {}
    for arm in fresh.ARMS:
        book = books[arm]
        # Check all three file hashes and the previously recorded deliveries
        # at homes 0 and 319. Then read home 160 from its own seal.
        info, tape, signs = clock_trial.read(folder/arm, key, book)
        path = folder/arm/'records'/key
        log = json.loads((path/'home.json').read_bytes())
        with np.load(path/'pass.npz') as data, np.load(path/'versions.npz') as versions:
            other, readings, hand, receipt = observer.delivered(
                log, dict(data), dict(versions), 160, corner_bundle=True)
        if (key != f"L2-{log['seed']}" or log['level'] != 2 or other != info
                or tape.keys() != readings.keys() or receipt['receiver'] != 160
                or receipt['active_sha256'] != book['receipts'][0]['active_sha256']):
            raise ValueError('incompatible delivery')
        np.testing.assert_array_equal(hand, signs)
        for field in tape:
            np.testing.assert_array_equal(tape[field], readings[field])
        receipts[arm] = receipt
        copies.append((info, tape, signs != 0))
    (info, tape, mask), (control, other, active) = copies
    if info != control or tape.keys() != other.keys():
        raise ValueError('wrong Loom control')
    for field in tape:
        np.testing.assert_array_equal(tape[field], other[field])
    np.testing.assert_array_equal(mask, active)
    return info, tape, receipts
