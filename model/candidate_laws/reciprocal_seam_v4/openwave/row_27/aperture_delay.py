"""Stopped charge transfer and a repeat-turn timing control on the Level 202 fork."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...dynamics import Sector
from . import aperture_clock as a
from . import fork_light as f

OUT = Path(__file__).with_suffix(".json")
D, G, H, V = f.FORK[3], f.G, a.H, 1549354372
EDGES = ((D, G), (H, G), (H, V))
STATIONS = (0, 2, 3)


def ranks():
    raw = (f.RUN / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == f.MANIFEST
    n = json.loads(raw)["owners"]
    keys = np.memmap(f.RUN / "material/keys.u64", dtype="<u8", mode="r", shape=(n,))
    adj = np.memmap(
        f.RUN / "material/neighbors.u32", dtype="<u4", mode="r", shape=(n, 3)
    )
    rows = np.memmap(f.RUN / "material/rows.u8", dtype="u1", mode="r", shape=(n, 48))

    def order(x, y):
        i = np.searchsorted(keys, x)
        assert keys[i] == x
        (j,) = np.flatnonzero(keys[adj[i]] == y)
        return int(rows[i, 8 + 2 * j]) + 256 * int(rows[i, 9 + 2 * j])

    return [[order(x, y), order(y, x)] for x, y in EDGES]


def stock(h, stop, v=5):
    """Symmetry reduces the independent D mixture to three basis launches."""
    hist = np.zeros(3)
    for d in (1, 2, 3):
        s = Sector(EDGES, {D: d, G: 1, H: h, V: v}, [0] * 3)
        marks = abs(s.evolve(stop)) ** 2
        for prob, (dg, hg, hv) in zip(marks, s.fluxes, strict=True):
            if dg:
                assert prob == 0
                continue
            hist[((0, 0), (0, -4), (4, -4)).index((hg, hv))] += prob / 3
    return hist


def field():
    data = (
        json.loads(f.OUT.read_bytes())["ports"]
        | json.loads(a.OUT.read_bytes())["extra_ports"]
    )
    read = f.cached(data)
    assert all((y, True) in read(x).values() for x, y in EDGES)
    assert read(H)[8] == (V, True) and read(H)[0] == (G, True)
    return a.chart(read), read


def drive(chart, port, mirror=None, gain=0, stop=7, pilot=0, charge=1, hg=0):
    """Electric change on port and optionally H0. Pilot uses port only."""
    bank, d, lap = chart
    v = bank[:, port]
    q = v * 0
    flux = pilot * v
    inward = charge * v - hg * (bank[:, 0] + bank[:, 1])
    direct = charge * sp.eye(4)[:, port]
    out = [direct]
    for _ in range(stop):
        flux -= (inward + lap * q) / 3
        q += d * flux
        out.append(direct + bank.T * q)
        if mirror is not None:
            flux += gain * bank[:, mirror] * out[-1][mirror]
    return sp.Matrix.hstack(*out)


def timing(chart, source, mirror):
    off = drive(chart, source)
    plus, minus = [drive(chart, source, mirror, k) for k in (1, -1)]

    def first(row):
        return next([n, str(x)] for n, x in enumerate(row) if x)

    return dict(
        odd=first((plus - minus)[source, :] / 2),
        even=first(((plus + minus) / 2 - off)[source, :]),
    )


def resolve(t, u, v):
    """Single-odd, mixed and single-even onsets with a one-local-step self response."""
    t = sp.Matrix(t)
    u = sp.Matrix(u)
    v = sp.Matrix(v)
    h = t * sp.ones(3, 1) - u
    # Self reference clocks are c[i] and self responses take one such count.
    b = t - h * sp.ones(1, 3)
    c = sp.diag(1, b[0, 2] / b[1, 2], b[0, 1] / b[2, 1])
    lag = c * (v - t)
    b = c * b
    turns = []
    delays = []
    for j in range(3):
        i, k = (j + 1) % 3, (j + 2) % 3
        assert b[i, j] == b[k, j] and lag[i, j] == lag[k, j]
        turns.append(lag[i, j] - c[j, j])
        delays.append(turns[j] + (c * h)[j] - b[i, j])
    legs = [
        ((c * h)[i] + (c * h)[j] - delays[i] - delays[j]) / 2
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    assert min(turns + delays) >= 0 and min(legs) > 0 and min(c.diagonal()) > 0
    return dict(rates=list(c.diagonal()), waits=turns, delays=delays, legs=legs)


def results(orders):
    assert orders == [[10, 10], [11, 11], [35, 35]]
    chart, read = field()
    prior = a.replay()
    transfers = []
    turns = []
    for i in STATIONS:
        a0, port = a.PORTS[i]
        x, live = read(a0)[port]
        assert live
        s = Sector([(a0, x)], {a0: 1, x: 5}, [0])
        transfers.append(float((abs(s.evolve(1)) ** 2 @ s.fluxes)[0]))
        turns.append([timing(chart, i, j) if i != j else None for j in STATIONS])
    o, v = (
        [[entry[key][0] if entry else 0 for entry in row] for row in turns]
        for key in ("odd", "even")
    )
    assert o == prior["single_onsets"]
    clock = resolve(o, prior["mixed_onsets"], v)
    same, different = [stock(h, 6) for h in (1, 2)]
    # H0 = -(H8+H2) in signed face incidence. The two receivers see no direct term.
    endpoints = [
        drive(chart, 0, stop=3, charge=hv, hg=hg)
        for hg, hv in ((0, 0), (0, -4), (4, -4))
    ]
    arms = []
    for w in (1 / 3, 2 / 3, 1):
        probs = (1 - w) * same + w * different
        hg = 4 * probs[2]
        hv = -4 * (probs[1] + probs[2])
        signals = sum(
            (p * m for p, m in zip(probs, endpoints, strict=True)), sp.zeros(4, 4)
        )
        arms.append(
            {
                "w": w,
                "s": w / 4 + 1 / 6,
                "probabilities": probs.tolist(),
                "HG": hg,
                "HV": hv,
                "P8_2": float(signals[2, 2]),
                "R10_3": float(signals[3, 3]),
            }
        )
    return dict(
        manifest_sha256=f.MANIFEST,
        priority_forward_reverse=orders,
        arms=arms,
        pilot_P8_2=str(prior["at_P_2"][0]),
        pilot_R10_3=str(prior["at_R_3"][0]),
        single_contact_mean=transfers,
        turns=turns,
        clock=clock,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    orders = (
        ranks()
        if parser.parse_args().mounted
        else json.loads(OUT.read_bytes())["priority_forward_reverse"]
    )
    print(json.dumps(results(orders), indent=2, default=str))
