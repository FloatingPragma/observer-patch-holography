"""A passive observer reads a distant clock type from repeated face answers."""

from fractions import Fraction as F
from itertools import product
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from . import current, quiet_echo
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
# Listener, face, relay, source.
PANELS = ((10, 4, 6, 0), (0, 0, 3, 8), (0, 11, 16, 11))
CENTERS = {"D": 617068447893, "T": 617072028834, "iid": 617072026971}
SCALE = 10**12
ERROR = 40
MARK = F(1, 48)
CUT = F(617070238, 10**9)


def geometry(sim):
    """Check all contacts, including passive faces sharing the source and relay."""

    def together(i, j):
        return any(i in f and j in f for f in sim.face_homes)

    ports = {
        tuple(map(int, p)): int(q)
        for p, q in zip(sim.mesh.pair, sim.mesh.port, strict=True)
    }

    def edge(i, j):
        return ports.get(tuple(sorted((i, j))))

    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    assert len(ports) == 30 and len(sim.face_homes) == 12
    for listener, f, relay, source in PANELS:
        assert {listener, relay} <= set(sim.face_homes[f])
        assert not together(listener, source) and edge(listener, source) is None
        assert edge(listener, relay) is None and edge(source, relay) == 0
        for h in (source, relay):
            assert touch(sim, {h}) == F(11, 80)
            assert sorted(v for pair, v in ports.items() if h in pair) == [0, 1, 5]
        assert 2 * F(11, 80) - touch(sim, {source, relay}) == F(1, 15)
    assert not together(4, 10) and edge(4, 6) is None
    for x, y in product((8, 18), (11, 10)):
        assert not together(x, y) and edge(x, y) is None
    for x in (8, 18, 11, 10):
        assert not together(x, 0) and edge(x, 0) is None
    for x, y in product((3, 16), (8, 18, 11, 10)):
        assert (edge(x, y) is not None) == ((x, y) in ((3, 8), (16, 11)))
    assert edge(3, 16) is None
    assert [k for k, f in enumerate(sim.face_homes) if 0 in f and 3 in f] == [0]
    assert [k for k, f in enumerate(sim.face_homes) if 0 in f and 16 in f] == [11]
    return ports


def exact_maps(mode):
    """Interval channel for a single proposal, before any conditioning on replies."""
    turns = current.frame()[0]
    iv = turns[0, 1][0, 0].ctx
    d = iv.exp(((3 + iv.sqrt(5)) / 2 - 3) / 16)
    g, m = (iv.exp(-iv.mpf(i) / 16) for i in (3, 2))
    omega = 3 / (1 / g + 2 / m)
    one = np.array([iv.mpf(1)] * 9)
    conj = np.vectorize(lambda v: iv.mpc(v.real, -v.imag), otypes=[object])

    def lift(x):
        return np.kron(x, conj(x))

    r = np.array([iv.exp((-iv.mpf("0.5") + iv.mpc(0, 1)) * k / 16) for k in (3, 2, 2)])
    w = np.array([iv.sqrt(1 - p) for p in (g, m, m)])
    ready = lift(r)
    total = ready + lift(w)
    eye = np.eye(9, dtype=object)
    both = mode == "T"
    rate = iv.mpf(11) / 80
    load = iv.mpf(13) / 1200
    P = np.diag(np.kron(one, total) if both else total)
    S = np.diag(np.kron(one, ready) if both else ready) * d**4
    diag = one + (total - one) * rate
    if both:
        diag = (
            np.kron(diag, one)
            + np.kron(one, diag - one)
            + np.kron(total - one, total - one) * (iv.mpf(1) / 15)
        )
    full = np.diag(diag)
    for s in (-1, 1):
        U = {p: lift(turns[p, s][:3, :3]) for p in (0, 1, 5)}
        private = (U[1] + U[5] - 2 * eye) * ready
        if both:
            opp = lift(turns[0, -s][:3, :3])
            full += (np.kron(eye, private) + np.kron(private, eye)) * (load * d)
            full += (
                np.kron(U[0] * ready, opp * ready) - np.diag(np.kron(ready, ready))
            ) * load
        else:
            gate = {"D": d, "iid": omega}[mode]
            full += private * (load * d) + (U[0] - eye) * ready * (load * gate)
    return iv, full, P, S, omega * d**4


def calculation(mode):
    iv, full, passive, stable, single = exact_maps(mode)
    identity = np.eye(len(full))
    mark = 1 / 48
    skipped = full - passive / 48
    # Solve in floating point. Check the two-step reward plus a bounded
    # change of potential directly against interval channels below.
    no = current.as_complex(skipped)
    plain = current.as_complex(passive)
    hit = current.as_complex(stable)
    resolve = np.linalg.solve(identity - no, identity * mark)
    step = plain @ resolve
    good = hit @ resolve
    trace = np.eye(3).ravel()
    v = np.diag([1, exp(-1 / 16), exp(-1 / 16)])
    v = (v / np.trace(v)).ravel()
    if mode == "T":
        trace = np.kron(trace, trace)
        v = np.kron(v, v)
    np.testing.assert_allclose(step @ v, v, rtol=0, atol=1e-13)
    reward = trace @ good @ good
    center = CENTERS[mode]
    mean = center / SCALE
    assert abs(reward @ v - mean) < 2e-12
    potential = np.linalg.solve(
        (identity - step @ step + np.outer(v, trace)).T, reward - (reward @ v) * trace
    )

    def exact(z):
        if len(z) == 81:
            matrix = z.reshape(3, 3, 3, 3).transpose(0, 2, 1, 3).reshape(9, 9)
            herm = (matrix + matrix.conj().T) / 2
            z = herm.reshape(3, 3, 3, 3).transpose(0, 2, 1, 3).ravel()
        else:
            z = ((z.reshape(3, 3) + z.reshape(3, 3).conj().T) / 2).ravel()
        return np.array([iv.mpc(float(x.real), float(x.imag)) for x in z])

    def apply(x, y):
        # y is the unnormalized row after the compulsory face question.
        # x is a proposed row just before all skipped offers.
        estimate = exact(x)
        residual = 48 * (estimate - estimate @ skipped) - y
        return estimate, sum(abs(t) for t in residual)

    b = exact(potential)
    assert sum(abs(x) ** 2 for x in b) < 1
    q, eps = apply(potential @ step, b @ passive)
    r, err = apply(trace @ good, trace @ stable)
    s, final = apply(potential @ step @ step + reward, q @ passive + r @ stable)
    diff = s - b - trace * (iv.mpf(center) / SCALE)
    assert eps + err + final + sum(abs(t) for t in diff) < iv.mpf(ERROR) / SCALE
    assert iv.mpf("0.78524317670") < single < iv.mpf("0.78524317671")
    return [(center - ERROR) / SCALE, (center + ERROR) / SCALE]


def native(sim):
    # Compare the full two-site unmarked map with an independent grouping.
    p, skip, yes, no, r = quiet_echo.kernels(sim)
    full = skip + r * (p[4] * yes + (1 - p[4]) * no)
    np.testing.assert_allclose(
        full, current.as_complex(exact_maps("T")[1]), atol=2e-14, rtol=0
    )
    return True


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    sim.reserve2.fill(6)
    sim.energy2 = sim.total()
    sim.check()
    geometry(sim)
    assert native(sim)
    table = {s: calculation(s) for s in CENTERS}
    assert table["T"][0] > table["iid"][1] > table["D"][1]
    gap = F(CENTERS["T"] - CENTERS["D"] - 2 * ERROR, SCALE)
    n = 24_000_000_000_000
    margin = min(
        F(CENTERS["T"] - ERROR, SCALE) - CUT, CUT - F(CENTERS["D"] + ERROR, SCALE)
    )
    assert 2 * (n * margin - 2) ** 2 > 6 * 9 * n and 2 * exp(-6) < 0.005
    return dict(
        panels=list(map(list, PANELS)),
        single=[0.78524317670, 0.78524317671],
        pairs=table,
        two_answer_gap=float(gap),
        four_answer_gap=float(gap**2 / 2),
        threshold=float(CUT),
        pairs_per_arm=n,
        either_error_upper=0.005,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Distant clock reading changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
