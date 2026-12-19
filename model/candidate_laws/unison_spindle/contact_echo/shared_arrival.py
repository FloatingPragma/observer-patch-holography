"""Three gated comparisons. Only the original allocation was observed."""

from itertools import product
import json

import numpy as np

from ...chime import sphere
from ...unison_loom import law as loom
from .. import clock_trial as trial, law, trial_booking as booking
from . import audit, meters, routes

KEY = 'L2-7093'
SOURCE, STATION, CONTACT = 127, 186, 458


def assignments(circuit, words, flips, gate, relay, stop):
    """Eight complete transfer lists through reunion. Change no other decision."""
    out = {}
    for choices in product((0, 1), repeat=3):
        bits = flips.copy()
        bits[[0, 3, 12], [gate, gate, relay]] = choices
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
            if choices in out:
                np.testing.assert_array_equal(out[choices], new)
            out[choices] = new
    np.testing.assert_array_equal(out[1, 1, 1], words[:, :stop+1])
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
    relay, = np.flatnonzero(c.index == 120)
    if c.order[relay] != (STATION, 257) or not bits[12, relay]:
        raise ValueError('different relay comparison')
    codes = words[c.ends[0], :, c.slots[0]].T.tolist()
    stop, paths = c.trace(codes, bits.tolist(), 12, int(relay))
    expected = [(12, 257), (13, 259), (14, 258), (14, 121), (15, 126), (16, SOURCE)]
    if paths[1][:len(expected)] != expected or stop != 23:
        raise ValueError('different return from the relay')
    table = assignments(c, words, bits, gate, relay, stop)
    # First digit records the incoming load and second digit its peer.
    slot = info['partners'][SOURCE].index(124)
    send = info['partners'][STATION].index(257)
    rows = []
    for v in table.values():
        u = int(v[SOURCE, 3, slot])
        r = int(v[STATION, 12, send])
        rows.append([u//27+u//9 % 3,
                     int(v[STATION, first.receive, 2])//3 % 3,
                     r//27+r//9 % 3,
                     int(v[SOURCE, first.back, 2])//3 % 3])
    return dict(manifest=booking.digest(path), markers=[r.markers() for r in trips],
                meetings=[first.matched, stop], assignments=rows)


if __name__ == '__main__':
    print(json.dumps({arm:resolve(src.HERE) for arm, src in
                      [('spindle', law), ('loom', loom)]}, indent=2))
