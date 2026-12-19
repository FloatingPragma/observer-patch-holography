"""Identify charged routes from Spindle detector events and test them electrically."""
import json

import numpy as np

from ..unison import charge_modes, charge_paths as cp
from ..unison_loom import balance, charge_choice
from . import charged_flight as cf


PREFIX = 5


def select(contacts, initial, fired, read):
    """Ask the first separating comparison until one legal history remains."""
    cases = list(cp.completions(contacts, initial, fired))
    if not cases:
        raise ValueError("no charge record fits the detectors")
    a, _, i, _ = contacts
    order = cp.order(contacts)
    outcomes = np.stack([case[:, a[order], i[order]+1] for case in cases])
    keep = np.arange(len(cases))
    queries = []
    while len(keep) > 1:
        t, j = np.argwhere(np.ptp(outcomes[keep], axis=0))[0]
        e = order[j]
        alternatives = outcomes[keep, t, j]
        if np.ptp(alternatives) != 1:
            raise ValueError("first difference must be a spare")
        bit = read(t, e)
        queries.append((int(t)+PREFIX+1, int(e), int(bit)))
        keep = keep[alternatives == alternatives.min()+int(bit)]
    return cases[keep.item()], len(cases), queries


def meter(info, tape, start):
    """Electric kick after removing the measured loop force."""
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = C*(2/abs(C).sum(axis=0))
    loops = tape["rate"][start:]
    z = (2*loops[:, :, 1]-3*loops[:, :, 3])/5
    opening = (tape["lo"][start:]+tape["hi"][start:])/2
    return tape["close"][start:]-opening+z@B.T, B


def charge(y, B, events):
    w = np.zeros_like(y)
    for t, e, direction, _, _ in events:
        w[t, e] = direction
    count = int(np.count_nonzero(w))
    if not count:
        return dict(count=0, value=None, error=None)
    if count != len(events):
        raise ValueError("duplicate detector event")
    variance = 6*count+39/25*np.sum((w@B)**2)
    return dict(count=count, value=float(np.sum(w*y)/count), error=float(np.sqrt(variance)/count))


def segment(y, B, events):
    """Use separate writes for the two halves, even on a multi-hop write."""
    first, last = events[0], events[-1]
    split = events[len(events)//2][0]
    early = [r for r in events if r[0] < split]
    late = events[len(early):]
    return dict(first=[PREFIX+1+first[0], first[1], first[3]],
                last=[PREFIX+1+last[0], last[1], last[4]], cut=PREFIX+1+split,
                all=charge(y, B, events), early=charge(y, B, early),
                late=charge(y, B, late))


def recover(contacts, fired, read):
    bits = np.array([[read(k, e) for e in range(len(contacts[0]))] for k in range(PREFIX)])
    initial = cp.prefix(contacts, fired[:PREFIX], bits)
    if np.any(initial < 0):
        raise ValueError("uncertain charge after five writes")
    return select(contacts, initial, fired[PREFIX:], lambda t, e: read(t+PREFIX, e))


def matched(key, info, tape, signs):
    """The Loom and Spindle hands differ. Count each common history once."""
    other, electric, hands, _ = charge_choice.booking(key)
    if (other != info or not np.array_equal(hands != 0, signs != 0)
            or set(tape) != set(electric)
            or any(not np.array_equal(tape[k], electric[k]) for k in tape)):
        raise ValueError("unmatched Loom delivery")
    return dict(signs=int(np.count_nonzero(hands)), changed=int(np.sum(hands != signs)))


def panel(key):
    info, tape, signs = cf.delivery(key)
    contacts = charge_modes.contacts(info)
    rows, cases, queries = recover(contacts, signs != 0,
                                   lambda t, e: tape["lo"][t, e] > tape["hi"][t, e])
    a, _, i, _ = contacts
    flux = rows[:, a, i+1]-rows[:, a, i]
    segments, losses, meetings, possible = cp.tracks(contacts, rows[0, :, 0], flux)
    # Reveal the original transaction words only to check the reconstruction.
    code = cf.clock.sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    words = code[:, PREFIX:].transpose(1, 0, 2)
    if (not np.array_equal(rows[:, :, :3], words//27)
            or not np.array_equal(rows[:, :, 1:], words//3 % 3)):
        raise ValueError("incorrect held-out path")
    # Use the sequential reader for every forecast. The exhaustive
    # enumeration above can see future activity and the stop.
    missing, decoded = cp.decode(contacts, signs != 0,
                                  lambda t, e: tape["lo"][t, e] > tape["hi"][t, e])
    path, moves, requests = decoded
    start = len(missing)
    held = code[:, start-1:, 2].T//3 % 3
    if (start > PREFIX or not np.array_equal(path, held)
            or not np.array_equal(moves[PREFIX-start:], flux)):
        raise ValueError("unmatched sequential recovery")
    scores = cp.forecast(charge_modes.stages(info), path[:-1], held[1:])
    y, B = meter(info, tape, PREFIX)
    data = dict(matched=matched(key, info, tape, signs), start=start,
                online_queries=len(requests), forecast=scores)
    for mark, name in ((-1, "vacancy"), (1, "double")):
        group = [s for (m, _), s in segments.items() if m == mark]
        pooled = [e for s in group for e in s]
        data[name] = dict(total=charge(y, B, pooled), segments=len(group),
                          longest=segment(y, B, max(group, key=len)) if group else None)
    return dict(writes=len(rows), tables=cases, queries=queries,
                initial=int((rows[0, :, 0] != 1).sum()), losses=losses,
                meetings=meetings, final={str(k):sorted(s) for k, s in possible.items()}, **data)


if __name__ == "__main__":
    print(json.dumps({key:panel(key) for key in cf.bookings()}, indent=2, allow_nan=False))
