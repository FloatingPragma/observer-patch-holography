"""Independent exchange signs, end recurrence and duration projection."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from . import end_duration as m

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def match(n, parity):
    eye = np.eye(n)
    swap = eye.copy()
    for j in range(parity, n - 1, 2):
        swap[[j, j + 1]] = swap[[j + 1, j]]
    return swap, (eye + 1j * swap) / (1 + 1j)


def signs(n):
    # Sum the local triple and open-end terms with no phase polynomial.
    eye = np.eye(n)
    x = [np.outer(i - j, i - j) for i, j in pairwise(eye)]
    q = (x[0] + x[-1]).astype(complex)
    for j in range(n - 2):
        a, b = (x[j + k] for k in (j % 2, 1 - j % 2))
        extra = eye - (1 + 1j) * a / 2
        q += a / 2 + extra.conj().T @ b @ extra
    return q


def test_duration_filter_every_input():
    for n in range(2, 23):
        eye = np.eye(n)
        x, a = match(n, 0)
        y, b = match(n, 1)
        u = b @ a
        turn, v = schur(u, output="complex")
        assert np.linalg.norm(np.triu(turn, 1)) < 1e-13
        d = m.G * (eye - (x + a.conj().T @ y @ a) / 2)
        p = v @ np.diag(np.diag(v.conj().T @ d @ v)) @ v.conj().T
        t = 1j * u
        f = (eye + t) / 2
        assert np.linalg.eigvalsh(f.conj().T @ f)[0] >= 0.5 - 1e-14
        np.testing.assert_allclose(
            p @ (eye + t), m.G * (eye + t + 1j * (t - eye)), rtol=0, atol=4e-14
        )
        np.testing.assert_allclose(
            f.conj().T @ p @ f, m.G * signs(n) / 4, rtol=0, atol=2e-14
        )
        if n % 2 == 0:
            assert abs(p[0, -1] + m.G / m.pell(n)) < 5e-15


def test_filtered_ports_on_the_chart():
    for panel in DOC["panels"]:
        f = panel["f"]
        links = m.wave.waves.wiring(False)
        s, ix, _ = m.wave.waves.short.alternating(links, f, m.wave.waves.PATH)
        a, b = m.wave.neutral.layers(s, ix)
        generator = [s._generator(layer)[np.ix_(ix, ix)] for layer in s.layers]
        d = (generator[0] + a.conj().T @ generator[1] @ a) / 2
        _, v = schur(b @ a, output="complex")
        prices = np.diag(v.conj().T @ d @ v).real - np.mean(s.electric)
        for position, key in [(0, "left_filter"), (3, "inside_filter")]:
            test = panel[key]
            x = np.eye(10)[position]
            out = s.evolve(2, x[np.argsort(ix)])[ix]
            filtered = (x + 1j * np.exp(2j * np.mean(s.electric)) * out) / 2
            direct = prices @ (abs(v.conj().T @ filtered) ** 2)
            assert abs(np.vdot(filtered, filtered) - test["success"]) < 1e-14
            assert abs(direct - test["centered_per_attempt"]) < 1e-12
            if f is None:
                assert abs(direct - m.G * signs(10)[position, position] / 4) < 1e-14
                assert abs(direct - test["from_phase"]) < 1e-14
            elif position == 0:
                assert direct - test["from_phase"] > 0.000024
