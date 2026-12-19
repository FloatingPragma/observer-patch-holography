"""Reconstruct all four messages from the late receivers' common disclosures."""
import json
from pathlib import Path
import subprocess

import numpy as np

from ...chime import ports
from ...unison_loom import balance, reader
from ..paired_signals import choice
from ..registration import prefix, split
from ..spectroscopy import booking as spectra, drive, extra, matched, report
from . import booking


def archive(root, other):
    pins = json.loads(Path(report.__file__).with_suffix('.json').read_bytes())['manifests']
    pin = json.loads(Path(extra.__file__).with_suffix('.json').read_bytes())['manifest']
    yield from split.deliveries(root, keys=spectra.KEYS, manifests=pins)
    yield from matched.additional(other, pin)


def fresh(root, pins):
    return split.deliveries(root, keys=booking.KEYS, manifests=pins)


def disclose(info, tape):
    """Select and erase before sending any meter records to the decoder."""
    bits = tape['lo'] > tape['hi']
    pair = choice.choose(info, bits)
    if pair is None:
        return 'no pair'
    ledger = choice.disclosed(info, bits, pair)
    if ledger is None:
        return 'selection changes'
    if pair[0]+choice.LONG >= info['passes']:
        return 'short follow-up'
    layout = {key:info[key] for key in ('level', 'faces', 'neighbors', 'partners', 'ballots')}
    return layout, tape['lo'][0]-tape['hi'][0], pair, ledger[:pair[0]+choice.LONG+1]


def native(layout, contrast, current, ldc):
    """Replay only the declared controls in the arithmetic of the standalone run."""
    payload = dict(layout=layout, contrast=contrast.tolist(), current=current.tolist())
    path = Path(drive.__file__).with_suffix('.mjs')
    raw = subprocess.check_output(['node', path, ldc, 'meters'],
                                  input=json.dumps(payload), text=True)
    loops, closing = map(np.array, zip(*json.loads(raw), strict=True))
    return loops.reshape(len(current), -1, 4), closing


def alternate(layout, contrast, current):
    """Independent loop derivatives and a Taylor drift."""
    mesh = reader.layout(layout)
    link = reader.pulses(ports.H[mesh.port], np.sqrt(reader.S)*contrast/2)
    field = np.zeros_like(link)
    loops, closing = [], []
    for flux in current:
        values, grad = reader.loops_and_gradient(mesh, link)
        loops.append(values)
        field += flux[:, None, None]*reader.Y-reader.H*grad
        closing.append(field[:, :3, :3].trace(axis1=1, axis2=2).imag)
        link = link@reader.drift(field)
    return np.stack(loops), np.stack(closing)


def branch(ledger, pair, word):
    u, t, e = pair
    current = ledger.copy()
    current[[t, u], e] += word
    current[[t+1, u+1], e] -= word
    return current


def forecasts(layout, contrast, pair, ledger, ldc):
    """Predicted loop components, opening means and closing readings for all words."""
    native_rows, other_rows = [], []
    for word in prefix.WORDS:
        current = branch(ledger, pair, word)
        for dest, (loops, closing) in (
                (native_rows, native(layout, contrast, current, ldc)),
                (other_rows, alternate(layout, contrast, current))):
            opening = np.vstack([np.zeros_like(closing[0]), closing[:-1]])
            dest.append((loops, np.stack([opening, closing], axis=-1)))
    return tuple(tuple(map(np.stack, zip(*panel, strict=True)))
                 for panel in (native_rows, other_rows))


def observed(tape):
    return tape['rate'], np.stack([(tape['lo']+tape['hi'])/2, tape['close']], axis=-1)


def groups(layout, edge):
    links = balance.loops(layout, balance.design(layout)[0]) != 0
    for name, rings in prefix.groups(layout, edge).items():
        contacts = links[:, rings].sum(axis=1) == 2
        if contacts[edge] or not contacts.any():
            raise ValueError('bad contact selection')
        yield name, (rings, contacts)


def word_at(tape, pair):
    u, t, e = pair
    return (tape['lo'][[t, u], e] > tape['hi'][[t, u], e]).astype(int)
