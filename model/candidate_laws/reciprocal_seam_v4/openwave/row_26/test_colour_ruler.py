"""Independent exchange, filter, and held-response checks on one source."""

from fractions import Fraction
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest

from . import colour_ruler as c


def same(a, b):
    np.testing.assert_allclose(a, b, atol=2e-13, rtol=0)


def test_exact_contraction():
    # Matrix order D G H. Integer real and imaginary parts of twice the propagator.
    eye = np.eye(27, dtype=int).reshape((3,) * 6)
    dg = eye.swapaxes(0, 1)
    gh = eye.swapaxes(1, 2)
    s = np.eye(9, dtype=int).reshape((3,) * 4).swapaxes(0, 1).reshape(9, 9)
    ident = np.eye(9, dtype=int)

    def contract(u):
        return np.einsum("abccef->abef", u).reshape(9, 9)

    real = contract(eye - dg.swapaxes(1, 2))
    imag = contract(dg + gh)
    assert np.array_equal(real, s - 3 * ident)
    assert np.array_equal(imag, 2 * ident)
    assert np.array_equal(real.T @ real + imag.T @ imag, 8 * ident + 6 * (ident - s))
    assert np.array_equal(real.T @ imag, imag.T @ real)


def test_lottery_and_reuse_for_nonunital_channel():
    p = c.COLOUR
    z = c.ONE - p - p.conj()
    assert c.ports() == dict(D=8, H=0, I=2)
    same(p.mean(axis=0), c.MIXED)
    same(z @ z, z)
    same(z @ p, 0)
    same(np.mean([np.kron(t, t) for t in [*p, *z]], axis=0), (np.eye(9) + c.SWAP) / 12)
    rng = np.random.default_rng(251)
    q, _ = np.linalg.qr(rng.normal(size=(12, 3)) + 1j * rng.normal(size=(12, 3)))
    v = q.reshape(4, 3, 3)

    def apply(x):
        return np.einsum("rai,nih,rbh->nab", v, x, v.conj())

    assert np.linalg.norm(apply(c.ONE[None])[0] - c.ONE) > 0.1

    def match(x, y):
        return np.trace(apply(x) @ y, axis1=1, axis2=2).mean().real

    a, b = match(p, p), match(p, p.conj())
    same(match(z, z), 2 * (a + b) - 1)
    same(c.full_gain([a, b, 1 - a - b]), (sum(abs(u.trace()) ** 2 for u in v) - 1) / 8)


def test_all_preparations_span_and_endpoint_changes():
    # Diagonal, real-part and imaginary-part tests form 81 linearly independent projectors.
    e = np.eye(9)
    rays = [
        *e,
        *[
            (u + phase * v) / sqrt(2)
            for j, u in enumerate(e)
            for v in e[:j]
            for phase in (1, 1j)
        ],
    ]
    assert len(rays) == 81
    settings = c.turns(c.ports(), 0)
    for x in rays:
        gh = np.outer(x, x.conj())
        p = np.vdot(x, c.ODD @ x).real
        s = (p + 1 / 3) / 2
        same(c.local_reading(gh), s)
        gains = {
            ab: c.full_gain(c.frequencies(gh, *ab, settings))
            for ab in ("DH", "DI", "GH", "GI")
        }
        same(list(gains.values()), [3 * s / 4, (2 - 3 * s) / 8, 1 / 4, 1 / 8])
        eff = {"D": 0.45, "G": 0.74, "H": 0.39, "I": 0.92}
        same(
            c.price_fraction(
                {ab: q * eff[ab[0]] * eff[ab[1]] for ab, q in gains.items()}
            ),
            s,
        )
    with pytest.raises(ValueError):
        c.price_fraction(dict(DH=0, DI=0, GH=1, GI=1))


def test_geometry_and_failed_controls():
    report = c.report()
    raw = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())

    def compare(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k, v in x.items():
                compare(v, y[k])
        elif isinstance(x, str) or x is None:
            assert x == y
        else:
            same(x, y)

    compare(raw, report)
    gram = np.eye(3)
    for label, row in report["invariant_initial_odd"].items():
        s = (float(Fraction(label)) + 1 / 3) / 2
        same([row["local_active_odd"], row["from_remote_comparisons"]], [s, s])
        for ab, hits in row["paths"].items():
            gain = hits["full_gain"]
            same(hits["unturned_sign"], gain)
            d = hits["squared_distance"]
            if label == "1" and ab == "DI":
                assert d is None
                same([gain, hits["mixed_sign"]], [0, 0])
                continue
            if "G" in ab:
                same(d, 1)
            else:
                i, j = map("DHI".index, ab)
                gram[i, j] = gram[j, i] = 1 - d / 2
                same(d, 2 + 2 / sqrt(5))
        same(np.linalg.eigvalsh(gram)[0], 1 - 2 / sqrt(5))
    control = report["same_price_twisted_pair"]
    same(control["local_active_odd"], 1 / 6)
    same(control["from_remote_comparisons"], 1 / 6)
    dh = control["paths"]["DH"]
    assert (
        dh["squared_distance"] < 1.74 and dh["unturned_sign"] > dh["full_gain"] + 0.01
    )
    gains = {ab: h["full_gain"] for ab, h in control["paths"].items()}
    gains["DH"] *= 0.8
    assert abs(c.price_fraction(gains) - 1 / 6) > 0.02


def test_contact_balance_and_unselective_perturbation():
    # Direct entropy of the nine output eigenvalues after the first turn.
    swap = np.kron(c.SWAP, c.ONE)
    u = (np.eye(27) + 1j * swap) / (1 + 1j)

    def read(s):
        rho = np.kron(c.MIXED, c.invariant(2 * s - 1 / 3))
        active = np.trace((u @ rho @ u.conj().T).reshape(3, 9, 3, 9), axis1=0, axis2=2)
        same(active, c.invariant(s))
        vals = np.linalg.eigvalsh(active)
        h = -s * log(s) - (1 - s) * log(1 - s)
        return np.array([h, -vals @ np.log(vals) - h])

    h = 1e-5
    slope = (read(1 / 3 + h) - read(1 / 3 - h)) / (2 * h)
    np.testing.assert_allclose(slope, [log(2), -log(2)], atol=1e-9, rtol=0)
    assert read(1 / 3).sum() > read(1 / 4).sum() + 0.01
