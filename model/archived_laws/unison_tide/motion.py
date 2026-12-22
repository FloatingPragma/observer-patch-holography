"""Replay signed load transport against Tide hand increments from two inboxes."""
from hashlib import sha256
import json

import numpy as np
from scipy.special import expit

from ..chime import sphere
from ..unison import candidate, versions
from ..unison.round_screen import geometry
from ..unison_dwell.motion import evidence
from ..unison_dwell.read import receive
from .law import BOOKINGS, HERE
from .read import exposure
from .repeat import NEW

TIE = 1.e-10  # radians per active write


def increments(log):
    """For each requested write use only opening labels and chart incidences."""
    c = geometry.chart(log['faces'])
    u = exposure(log, c)[:, :, 0]
    d = expit(-np.sqrt(np.arange(1, len(u)+1))[:, None]*u)
    return versions.THETA*np.sqrt(d[:, log['faces']]).mean(axis=2)


def classify(words, gap):
    """Signed deviations from one. Positive gap means end i has a slower hand."""
    words = np.asarray(words, dtype=int)
    a, b = words//27-1, words//9 % 3-1
    x = words//3 % 3-1
    free = np.abs(a) + np.abs(b) == 1
    negative = free & (a+b < 0)
    unequal = free & (np.abs(gap) > TIE)
    slow = unequal & ((x != 0) == (gap > 0))
    return dict(singles=(a == 0) & (b == 0), ambiguous=a*b > 0,
                opposite=a*b < 0, solitary=free, moved=free & (x != a),
                negative=negative, negative_moves=negative & (x != a),
                tie=free & ~unequal, unequal=unequal, slow=slow)


def score(log):
    visits, order, *_ = candidate.appointments(log)
    if visits != log['partners']:
        raise ValueError('appointment mismatch')
    layers = sphere._layers(order, visits)
    _, i, j, slot, _ = np.concatenate(layers, axis=1)
    n, t = len(visits), log['passes']
    codes = sphere._codes(log).reshape(n, t, 3).astype(int)
    hand = increments(log)
    masks = classify(codes[i, :, slot].T, hand[:, j]-hand[:, i])
    totals = {name: int(mask.sum()) for name, mask in masks.items()}
    totals['contacts'] = len(i)*t
    if (totals['opposite'] != log['strict_repairs'] or
            sum(totals[k] for k in ('singles','ambiguous','opposite','solitary'))
            != totals['contacts']):
        raise ValueError('contact count mismatch')
    # Forecast all writes in parallel from their own observed opening loads.
    start = (codes[:, :, 0]//27-1).T
    end = (codes[:, :, 2]//3 % 3-1).T
    mean = start.astype(float)
    for _, a, b, _, _ in layers:
        mean[:, a] = mean[:, b] = (mean[:, a]+mean[:, b])/2
    totals['average_sse'] = float(np.sum((end-mean)**2))
    totals['frozen_sse'] = int(np.sum((end-start)**2))
    return totals


def trial(folder, entry):
    log, tape, _, receipts = receive(folder)
    if (receipts != entry['receipts'] or log['passes'] != entry['writes']
            or log['stop_flags'][-1] == 3 or tape['lab'].size
            or tape['rate'][:, :, 3].any()):
        raise ValueError('wrong receipt or preparation')
    return dict(key=folder.name, writes=log['passes'], receipts=receipts,
                totals=score(log))


def panel(root, manifest, bookings):
    raw = manifest.read_bytes()
    entries = json.loads(raw)
    names = [f'L{level}-{seed}' for level, seed in bookings]
    if set(names) != set(entries):
        raise ValueError('incomplete panel')
    rows = [trial(root/name, entries[name]) for name in names]
    totals = {k: sum(t['totals'][k] for t in rows) for k in rows[0]['totals']}
    return dict(manifest_sha256=sha256(raw).hexdigest(), trials=rows,
                writes=sum(t['writes'] for t in rows), totals=totals,
                hand_test=evidence(totals['slow'], totals['unequal']),
                movement_test=evidence(totals['moved'], totals['solitary']))


def report():
    return dict(tie_radians=TIE,
                records=panel(HERE/'records', HERE/'manifest.json', BOOKINGS),
                repeat=panel(HERE/'repeat', HERE/'repeat_manifest.json', NEW))


if __name__ == '__main__':
    result = report()
    (HERE/'motion.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    for key in ('records', 'repeat'):
        print(key, {k: v for k, v in result[key].items() if k != 'trials'})
