"""Independent first paths, integer sign enumeration, and response recovery."""

from itertools import pairwise, product
import json
from pathlib import Path

from mpmath import iv
import numpy as np
import pytest

from ...runner import check
from . import front as f

DATA = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())
Q = 10**8


def test_replay_and_loops():
    check(f.read(), DATA)
    _, graph = f.m.wiring()
    for edge, bypass in zip(f.m.EDGES, DATA["paths"], strict=True):
        assert (bypass[-1], bypass[0]) == edge
        assert all(graph.has_edge(a, b) for a, b in pairwise(bypass))


def test_first_paths_and_hidden_price():
    for n, record in DATA["guides"].items():
        m = int(n) - 1
        lever = np.arange(m, 0, -1)
        np.testing.assert_allclose(
            record["neutral"], 2.0 ** np.arange(-1, -m - 1, -1), atol=1e-13, rtol=0
        )
        for key in ("native", "altered"):
            result = record[key]
            w = np.zeros(m)
            if key == "altered":
                w[:3] = [1, -2, 1]
            k = np.eye(m) / 108 + np.outer(w, w) / 2592
            assert w.sum() == w @ lever == 0
            np.testing.assert_allclose(result["matrix"], k, atol=1e-12, rtol=0)
            np.testing.assert_allclose(result["offset"], 0, atol=1e-12, rtol=0)
            observed = np.asarray(result["first"])
            gradients = np.asarray(record["patterns"]) @ k.T
            omega = np.hypot(np.pi / 4, 4 * gradients)
            expected = ((np.pi / 4 * np.sin(omega) / omega) ** 2).cumprod(axis=1)
            np.testing.assert_allclose(observed, expected, atol=1e-13, rtol=0)
            assert min(observed.ravel()) > 0.0004
            q = np.sqrt(2 / int(n)) * np.sin(
                np.pi * np.outer(lever[::-1], lever[::-1]) / int(n)
            )
            np.testing.assert_allclose(
                result["scaled_modes"], 108 * q.T @ k @ q, atol=1e-11, rtol=0
            )
            for name, held in result["held"].items():
                unit = np.asarray(held["u"])
                pure = q[:, np.argmax(abs(q.T @ unit))]
                np.testing.assert_allclose(
                    unit / np.linalg.norm(unit), pure, rtol=0, atol=1e-13
                )
                assert abs(held["scaled_price"] - 108 * pure @ k @ pure) < 1e-11
        native = record["native"]["held"]
        alt = record["altered"]["held"]
        np.testing.assert_allclose(
            native["broad"]["first"], native["fine"]["first"], rtol=0, atol=1e-13
        )
        for panel in (native, alt):
            for case in panel.values():
                for stop in case["stops"]:
                    np.testing.assert_allclose(
                        stop["observed"], stop["forecast"], rtol=0, atol=1e-10
                    )
        assert abs(record["altered"]["held"]["fine"]["scaled_price"] - 1) > 0.046
        assert abs(record["altered"]["held"]["middle"]["scaled_price"] - 1) < 1e-11
        # A zero ramp response on one or more links needs another reference.
        with pytest.raises(ValueError, match="reference"):
            f.invert(record["neutral"], [record["neutral"]] * (2 * m + 1))


def part(x):
    a = round(float(x.a) * Q)
    assert abs(x * Q - a) < 1
    return a


def gate(k, step):
    # Left price is 2k/27; the next site changes k by ±1. Zero denotes idle.
    d = iv.mpf(step) / 27
    g = iv.pi / 4 if step else iv.mpf(0)
    phase = iv.exp(-1j * (2 * iv.mpf(k) / 27 + d + g))
    if step:
        t = iv.sqrt(g * g + d * d)
        b = iv.sin(t) / t
        values = [
            phase * (iv.cos(t) + 1j * d * b),
            phase * 1j * g * b,
            phase * (iv.cos(t) - 1j * d * b),
        ]
    else:
        values = [phase, iv.mpc(0), phase]
    return [[part(z.real), part(z.imag)] for z in values]


def multiply(x, y):
    a, b = x[..., 0], x[..., 1]
    c, d = y[..., 0], y[..., 1]
    return np.stack([a * c - b * d, a * d + b * c], axis=-1)


def integer_returns(record):
    # All 2^m candidate directions with exact integer updates on the 1/Q grid.
    m = len(record["first_counts"])
    table = np.array(
        [[gate(k, s) for s in (-1, 0, 1)] for k in range(-m, m + 1)], dtype=np.int64
    )
    assert abs(table).max() <= Q
    s = np.array(list(product((-1, 1), repeat=m)))
    k = np.c_[np.zeros(len(s), int), s.cumsum(axis=1)] + m
    idle = table[k, 1, 0]
    v = np.zeros_like(idle)
    v[:, 0, 0] = Q
    for t in range(45):
        assert abs(v).max() < 2 * Q
        y = multiply(idle, v)
        for j in record["layers"][t % 3]:
            h = table[k[:, j], s[:, j] + 1]
            a, b = v[:, j], v[:, j + 1]
            y[:, j] = multiply(h[:, 0], a) + multiply(h[:, 1], b)
            y[:, j + 1] = multiply(h[:, 1], a) + multiply(h[:, 2], b)
        v = y // Q
    return (v[:, 0] ** 2).sum(axis=1) / Q**2


def test_sign_margin():
    previous = iv.dps
    try:
        iv.dps = 32
        for n, record in DATA["guides"].items():
            p = integer_returns(record)
            assert abs(p[-1] - record["native"]["home"]) < 7e-6
            assert min(abs(p[:-1] - p[-1])) > (0.00362 if n == "6" else 0.0351)
    finally:
        iv.dps = previous


def test_error_budget():
    eta = 2 * f.EPS / (0.0004 - f.EPS)
    dg = eta / 0.999
    dt = (eta + dg) / 2
    assert dg < 6e-10 and dt < 6e-10
    dz = 2 * dt / 0.018
    db = (dt / 2 + 1e-10 * dz) / 0.009
    dk = db + (dt / 2 + 0.011 * dz) / 0.009
    assert dz < 7e-8 and db < 4e-8 and dk < 1.6e-7
    assert 108 * np.sqrt(11) * (20 * dk + dz) < 0.0012
    assert 45 * (4 * 11 * (db + dz) + 2 * dg) < 0.00022
    assert 30 * (4 * 11 * (db + dz + 12 * dk) + 2 * dg) < 0.0027


def test_perturbed_decoder():
    rng = np.random.default_rng(73)

    def disturb(p):
        return np.array(p) + rng.choice([-f.EPS, f.EPS], size=np.shape(p))

    for record in DATA["guides"].values():
        for key in ("native", "altered"):
            data = record[key]
            g, b, k = f.invert(disturb(record["neutral"]), disturb(data["first"]))
            for e in (-0.001, 0.001):
                _, result, decision = f.orient(
                    g, b, k, record["layers"], data["home"] + e
                )
                assert decision["best"] == data["orientation"]["best"]
                assert np.linalg.norm(108 * (result - data["matrix"]), 2) < 0.0012
