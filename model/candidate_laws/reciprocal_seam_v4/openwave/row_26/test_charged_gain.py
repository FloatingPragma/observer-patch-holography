"""One-receiver entropy and action, including an interval test over the menu."""

from itertools import combinations
import json

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
from scipy.linalg import expm

from . import charged_gain as c
from .history_check import compare

DATA = json.loads(c.OUT.read_bytes())
iv = MPIntervalContext()
iv.dps = 32
G = iv.pi / 4
NU = iv.ln(2) / (4 * iv.ln(3))
SETTINGS = [(n, s) for n in range(4) for s in ((0, -1, 1) if n else (0,))]


def columns(d):
    # Conjugate the site test as a single complex off-diagonal entry.
    w = iv.sqrt(G * G + d * d)
    settings = {}
    for n, s in SETTINGS:
        b = iv.sin(w * n) / w
        z = iv.mpc(iv.cos(w * n), d * b) * iv.mpc(0, 2 * G * b)
        angle = s * iv.pi / 6
        pulled = z * iv.mpc(2 + iv.cos(angle), -iv.sin(angle)) / 3
        settings[n, s] = [pulled.real, -pulled.imag, 1 - 2 * (G * b) ** 2, iv.mpf(1)]
    return settings, [-NU, 0, NU * d / G, 1]


def det(cols):
    if len(cols) == 2:
        a, b = cols
        return a[0] * b[1] - a[1] * b[0]
    return sum(
        (-1) ** i * row[0] * det([r[1:] for j, r in enumerate(cols) if j != i])
        for i, row in enumerate(cols)
    )


def test_positive_rule_and_earliest_signs():
    assert NU > iv.mpf(".157")
    for j in range(28):
        data, target = columns(iv.mpf([j, j + 1]) / 864)
        for setting, (x, y, _, _) in data.items():
            if setting != (1, -1):
                assert x + iv.mpf(".09") * y > iv.mpf("-.132")
            if setting != (3, 1):
                assert x - iv.mpf(".09") * y > iv.mpf("-.132")
        rows = [data[key] for key in c.MENU]
        den = det(rows)
        for k in range(4):
            ratio = det([*rows[:k], target, *rows[k + 1 :]]) / den
            assert ratio > iv.mpf(".01")


def test_four_settings_necessary_and_one_fixed_lottery_fails():
    small, large = [columns(iv.mpf(i) / 216) for i in (1, 7)]
    for settings, goal in (small, large):
        for triple in combinations(settings.values(), 3):
            assert abs(det([*triple, goal])) > iv.mpf("2e-6")
    for key in SETTINGS[1:]:
        assert small[0][key][0] - large[0][key][0] > iv.mpf(".033")


def test_replay_and_held_controls():
    compare(
        c.read(),
        DATA,
        (
            "weights",
            "inferred_action",
            "pooled",
            "colour_hits",
            "common_pulse",
            "swapped_weights",
        ),
    )
    for row in DATA["releases"]:
        p, m, r = row["cases"].values()
        unit = DATA["unit"]
        gap = (m["pooled"] - p["pooled"]) / unit
        assert abs(gap - np.sqrt(3) * c.NU / 2) < 2e-12
        assert abs(2 * r["pooled"] - p["pooled"] - m["pooled"]) <= 2
        assert abs(m["common_pulse"] - p["common_pulse"]) / unit < 0.036
        assert abs((m["swapped_weights"] - p["swapped_weights"]) / unit - gap) > 0.029


def test_single_letter_entropy_and_common_gain_for_every_input():
    ports = list(c.ports())
    ident = np.eye(3)
    assert len(ports) == 12 and np.linalg.norm(sum(ports) - 4 * ident) < 1e-13
    for p in ports:
        assert (
            np.linalg.norm(p @ p - p) < 1e-13 and np.linalg.norm(p - p.conj().T) < 1e-13
        )
    for panel in DATA["releases"]:
        field = {480: 1, 481: 4}[panel["first"]]
        # Read the full joint word by resolving all six letters at the stop.
        h = c.words.panel(panel["first"], field)[0].hamiltonian
        goal = np.kron(ident, h - np.eye(2) * np.trace(h) / 2) * np.log(2) / (8 * c.G)
        derivative = np.zeros((6, 6), complex)
        # Independent matrix exponentials with the specified launch sign.
        for weight, (n, s) in zip(panel["weights"], c.MENU, strict=True):
            for p in ports:
                v = np.kron(ident, expm(-1j * n * h)) @ expm(
                    1j * s * np.pi / 6 * np.kron(p, c.LEFT)
                )
                ref = np.diag(v @ v.conj().T).real / 6
                assert abs(ref - 1 / 6).max() < 1e-14
                bulk = np.r_[ref[::2], sum(ref[1::2])]
                cost = -np.log(bulk[[0, 3, 1, 3, 2, 3]])
                m = v.conj().T @ np.diag(cost) @ v
                derivative += (
                    (m - np.trace(m) * np.eye(6) / 6) * weight / (12 * DATA["unit"])
                )
        assert np.linalg.norm(derivative - goal) < 3e-12
