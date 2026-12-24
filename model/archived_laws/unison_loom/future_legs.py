"""Future commitments constrain the first light trip even with changing waits."""
from hashlib import sha256
import json
from math import log1p
from typing import NamedTuple

import numpy as np

from . import gap_clock as gc


class Trip(NamedTuple):
    sender: int
    relay: int
    start: int
    lag: int
    later: tuple[int, ...]
    all_legs: int

    def ceiling(self, *, silent=False):
        count = self.all_legs if silent else len(self.later)
        return log1p(2/count)/(2*self.lag) if count else float('inf')


def trace(fired, a, b, start, lag):
    """Use a recorded sign at each end. Its value does not enter."""
    at = start+2*lag
    if a == b or min(start, lag) < 1 or at > len(fired):
        raise ValueError('invalid trip')
    if not (fired[start-1, a] and fired[start+lag-1, b] and fired[at-1, a]):
        raise ValueError('need three reset records')
    count = (len(fired)-at)//lag
    later = []
    for i in range(count):
        home = b if i % 2 == 0 else a
        found = np.flatnonzero(fired[at+lag-1:, home])
        if not len(found):
            break
        at += lag+int(found[0])
        later.append(at)
    return Trip(a, b, start, lag, tuple(later), count)


def read(key, book, saved):
    info, tape, signs, receipts = gc.receive(gc.HERE/'records'/key)
    if (receipts != book[key]['receipts'] or
            any(r['active_sha256'] != saved['active'] for r in receipts)):
        raise ValueError('different active commitments')
    gc.journal_range.active_chain(info, tape, signs, saved['active'])
    dist = gc.distances(info['neighbors'])
    fired = signs != 0
    trips = []
    for ids in saved['kept']:
        x, y, z = [saved['signs'][i] for i in ids]
        a, b = x[0], y[0]
        d = int(dist[a, b])
        if not (z[0] == a and x[2] == y[2] == z[2] and
                z[1]-y[1] == y[1]-x[1] == d):
            raise ValueError('inconsistent interval')
        trips.append(trace(fired, a, b, x[1]-x[2], d))
    return trips


def panel(groups, *, silent=False):
    def ceiling(t):
        return t.ceiling(silent=silent)
    winners = {k: min(rows, key=ceiling) for k, rows in groups.items()}
    bound = np.array([ceiling(t) for rows in groups.values() for t in rows])
    return dict(minima={k: dict(trip=t._asdict(), limit=ceiling(t)) for k, t in winners.items()},
                unbounded=int(np.isinf(bound).sum()),
                failures={g: [int((bound <= g*f).sum()) for f in (1., .5, .25)]
                          for g in (.01, .03, .05, .1)})


def run():
    manifest = (gc.HERE/'manifest.json').read_bytes()
    if sha256(manifest).hexdigest() != gc.HASH:
        raise ValueError('different preparation')
    book = json.loads(manifest)
    doc = json.loads((gc.HERE/'gap_clock.json').read_bytes())
    if doc['archive'] != gc.HASH:
        raise ValueError('different clock sample')
    groups = {k: read(k, book, v) for k, v in doc['histories'].items()}
    return dict(signs=panel(groups), commitments=panel(groups, silent=True))


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
