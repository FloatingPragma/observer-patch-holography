"""Audit the loop on all invariant triples and test the phase and clock controls."""

from itertools import permutations
import json
from math import atan, log, pi

import numpy as np

from . import wait_loops as w
from ..row_26.history_check import compare

DATA = json.loads(w.OUT.read_bytes())


def test_replay():
    compare(
        w.read(),
        DATA,
        ("repeats", "direct", "returned", "extra_pulse", "cosine_gain", "phase"),
    )
    assert DATA["proper_wait"] is None
    assert DATA["chart"]["holders"] == [291, 290, 481, 483, 480]


def test_three_site_identity():
    # Gaussian dyadics. Scale by 96 to clear non-dyadic denominators.
    eye = np.eye(27)
    order = np.arange(27).reshape(3, 3, 3)
    perm = {k: eye[order.transpose(k).ravel()] for k in permutations(range(3))}
    s, r = perm[1, 0, 2], perm[0, 2, 1]
    p, q, _ = [np.diag(x.ravel().astype(float)) for x in np.indices(order.shape) == 0]
    u, v = [(eye + 1j * x) / (1 + 1j) for x in (s, r)]
    d = v.conj().T @ u.conj().T @ q @ u @ v

    def launch(x):
        a = u.conj().T @ x @ u
        return 1j * (q @ a - a @ q)

    dc = p @ d + d @ p - 2 * p @ d @ p
    ds = 1j * (d @ p - p @ d)
    f = 6 * s - 2 * eye
    h = 3 * (u.conj().T @ r @ u + (r - s @ r @ s) / 2) - eye
    for residual in (
        96 * launch(p) - 4 * f,
        96 * launch(ds),
        96 * launch(dc) - 4 * h,
        96 * launch(d - dc) - f + 2 * h,
    ):
        assert all(np.vdot(g, residual) == 0 for g in perm.values())
    assert np.linalg.norm(launch(ds)) > 0.1  # the invariant restriction matters


def test_signed_loop_and_winding():
    e = 0.000010001
    odds = []
    for name, d in DATA["trials"].items():
        rates = np.asarray(d["repeats"]) / w.UNIT
        f, h = w.interpolate(rates)
        for key in ("returned", "extra_pulse"):
            echo = np.asarray(d[key]) / w.UNIT
            x, y = w.quadratures(rates, echo)
            if key == "returned":
                assert abs(x - h) + abs(y) < 5e-11
            else:
                assert abs(x - h * 3**0.5 / 2) + abs(y - h / 2) < 5e-11
                assert abs(echo[1, 1] - echo[0, 1] - f / 4) < 5e-11
            if name == "blank":
                assert d["phase"] is None
                assert abs(echo - 1 / 3).max() < 1e-11
        if name in ("reference", "one_percent"):
            odds.append(3 - 4 * rates[0])
            assert h - 3 * e > 0.034
            x, y = w.quadratures(rates, np.asarray(d["returned"]) / w.UNIT)
            assert atan((abs(y) + 4 * e) / (x - 4 * e)) < 0.0012
    p, q = sorted(odds)

    def slope(t):
        return log((1 - t) / (2 * t))

    assert (
        1.0079
        < slope(p + 4 * e) / slope(q - 4 * e)
        < slope(p - 4 * e) / slope(q + 4 * e)
        < 1.0097
    )
    assert 2 * pi * min(0.0079, 1 - 100 * 0.0097) > 0.049 > 0.0012 * (1 + 1.0097)
