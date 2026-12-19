"""An archived two-input example. Only the original allocation was observed."""

from itertools import product
import json

import numpy as np

from ...chime import sphere
from ...unison_loom import law as loom
from .. import clock_trial as trial, law, trial_booking as booking
from . import audit, meters, routes

KEY = 'L2-7093'
SOURCE, STATION, CONTACT = 127, 186, 458


def assignments(circuit, words, flips, gate, stop):
    """Four complete transfer lists. Change no other decision."""
    out = {}
    for pair in product((0, 1), repeat=2):
        bits = flips.copy()
        bits[[0, 3], gate] = pair
        for layers in circuit.orders:
            loads = words[:, 0, 0]//27
            history = []
            for t in range(stop+1):
                history.append(sphere._pass(loads, layers, bits[t]))
                flags = int((loads == 0).any())+2*int((loads == 2).any())
                if flags != circuit.flags[t+1]:
                    raise ValueError('changed termination')
            np.testing.assert_array_equal(loads, words[:, stop, 2]//3 % 3)
            new = np.stack(history, axis=1)
            if pair in out:
                np.testing.assert_array_equal(out[pair], new)
            out[pair] = new
    np.testing.assert_array_equal(out[1, 1], words[:, :stop+1])
    return out


def resolve(base):
    path = base/'manifest.json'
    info, tape, _ = trial.read(base, KEY, json.loads(path.read_bytes())[KEY])
    c, words, bits = routes.inputs(info, tape['lo']-tape['hi'])
    gate, = np.flatnonzero(c.index == CONTACT)
    if c.order[gate] != (124, SOURCE) or not bits[[0, 3], gate].all():
        raise ValueError('different preparation')
    trips = []
    for start in (0, 3):
        trip, = c.candidates(words, bits, only=(start, gate))
        _, _, delta = c.alternate(words, bits, trip)
        target = meters.readings(info, tape, words, delta, trip)
        audit.verify(info, tape, words, trip, CONTACT, target)
        trips.append(trip)
    first, second = trips
    # Compare exact incident contacts, including their local slot.
    if not (first.launch < second.launch and first.path[0][1:] == second.path[0][1:]
            and first.matched == second.matched and first.B == second.B == STATION
            and first.path[first.path.index((first.receive, 257, STATION)):] ==
            second.path[second.path.index((second.receive, 257, STATION)):]):
        raise ValueError('different arrivals')
    table = assignments(c, words, bits, gate, first.matched)
    # First digit records the incoming load and second digit its peer.
    slot = info['partners'][SOURCE].index(124)
    rows = []
    for v in table.values():
        u = int(v[SOURCE, 3, slot])
        rows.append([u//27+u//9 % 3,
                     int(v[STATION, first.receive, 2])//3 % 3,
                     int(v[SOURCE, first.back, 2])//3 % 3])
    return dict(manifest=booking.digest(path), markers=[r.markers() for r in trips],
                meetings=first.matched, assignments=rows)


if __name__ == '__main__':
    print(json.dumps({arm:resolve(src.HERE) for arm, src in
                      [('spindle', law), ('loom', loom)]}, indent=2))
