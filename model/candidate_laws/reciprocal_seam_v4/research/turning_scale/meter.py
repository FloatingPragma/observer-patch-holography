"""Operate the storage and delivery ports on fresh copies of the prepared array."""

from itertools import product

import numpy as np
from scipy.linalg import block_diag, expm

from ..two_lane import apparatus, counts, guide, reader
from . import frame

REST = (0, 0, 0)
CASES = ("add", "remove", "pair")


def start(filled, case):
    if case not in CASES:
        raise ValueError("Unknown booking")
    return block_diag(filled[0], float(case == "add"))


def ports(case):
    a = np.r_[frame.port(int(case == "remove")), 0]
    b = np.r_[frame.port(1), 0] if case == "pair" else np.eye(5)[4]
    return np.stack((a, b), axis=1)


def transfer(case, duration):
    v = ports(case)
    contact = expm(-1j*duration*guide.RATE*(np.eye(2)-guide.X))
    return np.eye(5)+v @ (contact-np.eye(2)) @ v.conj().T


def exchange(filled, case, duration=2):
    return guide.apply(start(filled, case), transfer(case, duration))


def charge(c):
    return float(np.trace(c[:4, :4]).real)


def events(filled, case):
    v = ports(case)
    x = v.conj().T @ start(filled, case) @ v
    side = int(case != "remove")
    return float((x[side, side]-np.linalg.det(x)).real)


def compare(blocks, routes, rng):
    """Choose one of the outputs uniformly, including both occupied and empty seats."""
    n = 4*len(blocks)
    work = np.zeros(7)
    for rho, turns in zip(blocks, routes, strict=True):
        for i, u in enumerate(turns):
            a = (frame.I+u)/2
            work[i] += np.trace(a @ rho @ a.conj().T).real
    return [counts.draw(rng, w/n) for w in work]


def work(filled, case, depth, rng):
    records = []
    for c in (start(filled, case), exchange(filled, case)):
        state = filled.copy()
        state[0] = c[:4, :4]
        p = c[4, 4].real
        store = p*np.outer(frame.DONOR, frame.DONOR)
        matchings = [[(i, 7+(i+j) % 7, 1) for i in range(7)] for j in range(7)]
        records.append(dict(
            full=compare(state, [frame.comparisons(k) for k in frame.GRID], rng),
            rest=compare(state[:1], [frame.comparisons(REST)], rng),
            station=apparatus.signs(store, matchings, rng),
            stock=counts.draw(rng, charge(c)/4)))
    return dict(stops=records, hits=counts.draw(rng, events(filled, case)), depth=depth)


def fringe(filled, case, k, t, rng, *, depth=0, reverse=False):
    """Use the collected zero pitch. A phase ramp shifts all other pitches disjointly."""
    if case == "pair" and any(k):
        raise ValueError("Use pair clock at rest")
    h = frame.block(k, reverse=reverse)+depth*frame.Q**2*frame.I/guide.PHASE_DENOMINATOR
    wait = block_diag(expm(-1j*t*h), np.exp(-1j*t*7*frame.G))
    x = ports(case).conj().T @ wait
    detector = guide.apply(exchange(filled, case, 1), x)
    return apparatus.interference(detector, 0, 1, rng)


def neutral(bank, k, rng):
    a = frame.port(bank)
    f = frame.flight(k, 1, q=0)
    d = frame.flight(REST, 1, q=0)
    c = np.array([1j*np.vdot(a, f @ a), np.vdot(a, d @ a)])/np.sqrt(2)
    return apparatus.interference(np.outer(c, c.conj()), 0, 1, rng)


def train(filled, rng):
    out = {}
    for bank, case in enumerate(CASES):
        scale = counts.calibrate(rng)
        stops = [dict(bill=work(filled, case, d, rng),
                      clock=fringe(filled, case, REST, 1, rng, depth=d)) for d in (0, 1)]
        kicks = [] if case == "pair" else [
            dict(wave=k.tolist(), clock=fringe(filled, case, k, 1, rng),
                 reference=neutral(bank, k, rng)) for k in np.eye(3, dtype=int)]
        out[case] = dict(scale=scale, stops=stops, kicks=kicks)
    return out


def read(scale, stops, hits, depth):
    def cost(name, size):
        a, b = [v[name] for v in stops]
        if len(a) != 7 or len(b) != 7:
            raise ValueError("Incomplete comparison set")
        terms = [counts.difference(counts.bounds(j), counts.bounds(i))
                 for i, j in zip(a, b, strict=True)]
        return reader.times(scale["gain"], [size*x for x in reader.plus(*terms)])

    a, b = [v["stock"] for v in stops]
    change = counts.difference(counts.bounds(b), counts.bounds(a))
    field = reader.times(scale["unit"], [4*9*depth*x for x in change])
    accepted = counts.bounds(hits)
    station = cost("station", 7)

    def net(price):
        return counts.ratio(reader.plus(price, station, field), accepted)

    return dict(station=station, field=field, accepted=accepted,
                all_ports=net(cost("full", 256)), price=net(cost("rest", 4)))


def prices(records):
    out = {}
    for c, measurements in records.items():
        scale = counts.scales(**measurements["scale"])
        bills = [dict(**read(scale, **s["bill"]), lag=reader.clock(s["clock"], c))
                 for s in measurements["stops"]]
        gaps = [reader.gap(d["clock"], d["reference"], c) for d in measurements["kicks"]]
        out[c] = dict(bills=bills, gaps=gaps, scale=scale)
    return out


def reserved():
    for k in product(range(4), repeat=3):
        if sum(k) > 1:
            yield k
