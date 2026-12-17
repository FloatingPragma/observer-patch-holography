"""Checks independent of the fitted phase and of the assignment of seconds."""

import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..journey.test_readings import assert_same
from . import read as c


def test_replay_and_stops():
    data = c.run()
    assert_same(
        data, json.loads(Path(c.__file__).with_name("receipt.json").read_text())
    )
    for cell in data["cells"].values():
        for s in cell["step"]:
            assert abs(s - pi / (2 * log(2))) <= data["step_error"]
        for name, stop in cell["stops"].items():
            forecast = 0.5 * stop["return_prediction_given_active"]
            assert (
                abs(stop["held_DBAC_fraction"] - forecast)
                < 0.5 * data["phase_error"] + 4 * c.EPS
            )
            if name == "both":
                assert abs(stop["held_DBAC_fraction"] - 0.5) < 4 * c.EPS
            if name in ("left", "right"):
                assert abs(stop["held_DBAC_fraction"] - 0.25) < 4 * c.EPS
    for r in data["tolman"]["stations"].values():
        lo, hi = r["proper_gap_ratio"]
        assert 1.3 < lo < sqrt(2) < hi < 1.51


def test_balanced_short_code_and_unbalanced_control():
    # Direct construction by paired rotations, without generator assembly.
    signed = c.path.BASIS
    even = c.delivery.EVEN
    for word in c.radii.CODES.values():
        v = c.echo.basis(c.echo.COMPLEMENT).copy().astype(complex)
        for symbol in word:
            if symbol == 1286:
                for a, b in ((4, 5), (6, 7)):
                    v[[a, b]] = v[[b, a]]
            else:
                i, j = c.path.PAIRS[symbol]
                for k in (0, 1):
                    rows = [2 * i + k, 2 * j + k]
                    v[rows] = c.path.QUARTER @ v[rows]
        for idx in ([0, 1], [2, 3]):
            h = signed[:, idx] @ signed[:, idx].T
            b = even[:, idx] @ even[:, idx].T
            c.close(v.conj().T @ h @ v, 0.5 * c.echo.ACTIVE)
            c.close(v.conj().T @ b @ v, 0.5 * (np.eye(3) - c.echo.ACTIVE))
        pilot = (v[:, 2] - 1j * v[:, 1]) / sqrt(2)
        for i in (2, 4):
            a, b = pilot[i : i + 2]
            value = (
                abs(a) ** 2 - abs(b) ** 2 + 1j * ((a - b) * (a + b).conjugate()).imag
            )
            assert abs(value) >= 0.25 - 1e-13
    w = c.echo.basis(c.echo.COMPLEMENT)[:4]
    c.close(w.T @ w, c.echo.ACTIVE)


def test_modular_for_both_banks_but_not_the_interrupted_code():
    for seq in c.radii.BALANCED.values():
        v = c.get_code(seq)
        left = c.echo.pulse(c.echo.LEFT)
        right = c.echo.pulse(c.echo.RIGHT)
        c.close(v.conj().T @ left @ v, np.diag([0.5 - 0.5j, 0.5 - 0.5j, 1]))
        c.close(v.conj().T @ right @ left @ v, np.diag([-1j, -1j, 1]))
        for i, s in enumerate(c.BANKS):
            frame = sqrt(2) * v[s]
            ref = frame.T.conj() @ (v[s] @ c.echo.RHO @ v[s].T.conj()) @ frame
            c.close(ref / np.trace(ref), c.echo.RHO)
            for beta in (1, 2 * pi, 5):
                gap = log(2) / beta
                c.close(np.exp(-beta * gap), 0.5)
                c.close(np.exp(-1j * beta * pi * gap / (2 * log(2))), -1j)
            part = (left, right)[i][s, s]
            c.close(frame.T.conj() @ part @ frame, np.diag([-1j, -1j, 1]))
