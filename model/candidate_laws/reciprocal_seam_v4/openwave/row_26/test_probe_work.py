"""Check the enrolled release, a direct pulse, and the two-observer prediction."""

from fractions import Fraction
from itertools import pairwise
import json

import numpy as np

from . import probe_work as p
from .history_check import compare

REC = json.loads(p.OUT.read_bytes())


def test_calibration():
    compare(
        p.read(),
        REC,
        (
            "even_stops",
            "net_work",
            "predicted_work",
            "probe_repeat_idle_then_pulse",
            "local_pulse_work",
        ),
    )
    rows = np.array(REC["even_stops"]) / p.UNIT
    c = (
        np.pi
        / 2
        * np.array([float(Fraction(z)) for z in REC["calibration"]["coefficients"]])
    )
    assert sum(abs(c[1:])) < 114.33 and sum(abs(c[-2:])) < 10.82
    gain = np.array(REC["net_work"]) / p.UNIT
    for before, after in ((0, 1), (2, 3)):
        delta = rows[after] - rows[before]
        assert max(abs(delta[:5, 0])) < 1e-9
        assert abs(c[-2:] @ delta[7:9, 0] - (gain[after] - gain[before])) < 2e-8
        assert gain[after] - gain[before] < -0.000319
    assert 2e-6 * (114.33 + 8 * np.pi) + 2e-8 < 0.00028
    assert REC["proper_volume"] is None


def test_native_path():
    chart = REC["chart"]
    path = [288, *chart["holders"]]
    links = list(pairwise(path))
    order = np.argsort([22, *chart["priorities"]])
    edges = [links[k] for k in order]
    values = tuple([1, *chart["field"]][k] for k in order)
    sec = p.sr.Sector(edges, dict(zip(path, (1, 1, 2, 2, 3, 3), strict=True)), values)
    assert [[order[k] for k in layer] for layer in sec.layers] == [[3, 1], [4, 0, 2]]
    assert all(v == values for v in sec.fluxes)
    words = [tuple(z[sec.owners.index(a)] for a in path) for z in sec.words]
    assert len(words) == 90
    one = np.eye(90)
    layers = []
    for choice in ((1, 3), (0, 2, 4)):
        op = np.exp(-31j / 108) * one
        for k in choice:
            ids = [words.index(w[:k] + (w[k + 1], w[k]) + w[k + 2 :]) for w in words]
            op = ((1 - 1j) * op + (1 + 1j) * op[ids]) / 2
        layers.append(op)
    for u in one:
        np.testing.assert_allclose(
            sec.evolve(2, u), layers[1] @ layers[0] @ u, rtol=0, atol=1e-13
        )


def test_sum_switch_work_and_local_pulse():
    # Unconditioned 288 with all three possible launch colours. Full six-body
    # comparison for the difference, keeping the probe's off-diagonal entries.
    q = p.b.fit()[0] - p.b.sr.inputs()[0]["reference"]
    y = np.kron(np.eye(3) / 3, q)
    sw = [np.arange(729).reshape((3,) * 6).swapaxes(k, k + 1).ravel() for k in range(5)]
    diag = np.arange(729)

    def price(m, k):
        return sum(
            np.pi / 4 * (m[diag, diag] - m[diag, s]).sum().real for s in sw[k::2]
        )

    def turn(m, s):
        z = (1 - 1j) * m + (1 + 1j) * m[s]
        return ((1 + 1j) * z + (1 - 1j) * z[:, s]) / 4

    total = 0
    for i in range(18):
        k = 1 - i % 2
        if i == 17:
            for sign in (1, -1):
                u = np.exp(sign * 1j * np.pi / 6 * (diag < 243))
                pulse = u[:, None] * y * u.conj()
                shift = price(pulse, 0) - price(y, 0)
                expected = REC["local_pulse_work"]
                assert abs(shift - (expected[1] - expected[0]) / p.UNIT) < 1e-8
                assert shift < -0.000047
        for s in sw[k::2]:
            y = turn(y, s)
        total += price(y, 1 - k) - price(y, k)
    assert abs(total + 0.00173335) < 1e-8

    # Discarding and replacing the probe after each B damps the
    # matched difference by 1/2 per sweep. The discarded marginal is zero.
    v = p.b.step(q, 0) / 4
    v = p.b.step(v, 1) / 4
    assert np.linalg.norm(v - q) < 1e-11
    assert np.linalg.norm(p.b.discarded(v, 0)) < 1e-11
    crossed = turn(np.kron(np.eye(3) / 3, v), sw[0])
    traced = sum(crossed[i : i + 243, i : i + 243] for i in range(0, 729, 243))
    assert np.linalg.norm(traced - q / 2) < 1e-11


def test_matching_coordinate():
    from . import two_volumes

    # Use the exact choice of J from the two-volume comparison, independently
    # of the numerical maximum entropy rival. Trace offsets cancel in changes.
    j, _ = two_volumes.hidden()
    y = 2 * p.stress.direction() / p.stress.DEN
    rates = p.propagate(np.stack((j, y)))
    work = 2 * np.pi * (rates[:, 0, 1:3] - rates[:, 9, 1:3]).sum(1)
    np.testing.assert_allclose(work, [-0.00173335, -0.00032003], atol=1e-8, rtol=0)
    e = 8 * 2 * np.pi * 1e-6 + 1e-8
    assert (abs(work[0]) + e) / (abs(work[1]) - e) < 6.7
    data = json.loads(two_volumes.OUT.read_bytes())
    e0 = data["error"][0]
    assert (data["J"][0] - e0) / (data["Y"][0] + e0) > 13.47
