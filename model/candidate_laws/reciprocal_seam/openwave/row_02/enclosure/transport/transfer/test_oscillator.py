"""Independent moving-charge and 48-level face-oscillator check of <delayed|early>."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np


LEAVES = {"024": (0, 2, 4), "015": (0, 1, 5), "123": (1, 2, 3)}
PRICES = {"024": (7, 7), "015": (5, 11), "123": (11, 5)}  # in units of 1/36
ROUTES = {"direct": (2,), "return": (3, 0, -4, 0, 3)}  # zero means one wait


def oscillator():
    # The six rim seams share one circulating electric coordinate y.
    a = np.diag(np.sqrt(np.arange(1, 48)), 1)
    y = 3 / 6**0.25 * (a + a.T)
    p = -3j * 6**0.25 * (a - a.T)

    def unitary(h):
        values, basis = np.linalg.eigh(h)
        return (basis * np.exp(-1j * values)) @ basis.conj().T

    electric, magnetic = 3 * y @ y, p @ p / 2
    step = unitary(magnetic / 54) @ unitary(electric / 54)
    ground = np.linalg.eigh(electric + magnetic - (p @ y + y @ p) / 2)[1][:, 0]
    kick = {d: unitary(p * d / 108) for d in (-18, -3, 0, 3, 18)}

    # Orient edges clockwise and from each rim owner to its own leaf.
    D = np.zeros((12, 12))
    for i in range(6):
        D[i, i] = D[i, i + 6] = 1
        D[(i + 1) % 6, i] = D[i + 6, i + 6] = -1
    lift = np.linalg.pinv(D)

    def price(q):
        e = lift @ q
        assert np.max(abs(D @ e - q)) < 1e-12 and abs(sum(e[:6])) < 1e-12
        return e @ e / 36

    def arm(key, program, bias):
        q = np.zeros(12, dtype=int)
        q[0] = -3
        q[6 + np.array(LEAVES[key])] = 1
        assert abs(price(q) - PRICES[key][0] / 36) < 1e-12
        # One common count after the source writes bias on every rim edge.
        u = step @ kick[6 * bias] @ ground
        pos = 0
        for move in program:
            if move == 0:
                u = step @ u * np.exp(-1j * price(q) / 3)
                continue
            for _ in range(abs(move)):
                nxt = (pos + (1 if move > 0 else -1)) % 6
                x, z = (pos, nxt) if move > 0 else (nxt, pos)
                assert q[pos] == -3 and q[nxt] == 0
                u = kick[q[z] - q[x]] @ u
                q[x], q[z] = q[z], q[x]
                pos = nxt
        assert pos == 2 and abs(price(q) - PRICES[key][1] / 36) < 1e-12
        return u

    return arm


def direct(n, bias):
    # The direct two-edge write adds 1 to the circulating coordinate.
    # Propagate that displacement n counts and the source one count longer.
    def evolve(y, counts):
        p = F(0)
        for _ in range(counts):
            p -= 2 * y
            y += p / 3
        return y, p

    y, p = evolve(F(1), n)
    source_y, source_p = evolve(F(bias), n + 1)
    dy = y - 1
    # Weyl phase for delayed inverse then early, plus the incident field.
    phase = p / 36 + (source_y * p - source_p * dy) / 18
    visibility = np.exp(-float((p - dy) ** 2 + 5 * dy**2) / (72 * np.sqrt(5)))
    return phase, visibility


def test_oscillator():
    cases = json.loads(Path(__file__).with_name("readings.json").read_text())["cases"]
    arm = oscillator()
    for key, (start, end) in PRICES.items():
        for name, route in ROUTES.items():
            for n in (1, 9):
                for bias in (-3, 0, 3):
                    waits = (0,) * n
                    early = arm(key, route + waits, bias)
                    delayed = arm(key, waits + route, bias)
                    z = np.vdot(delayed, early)
                    row = cases[key]["tests"][name][str(n)][str(bias)]
                    phase = F(row["phase"])
                    assert abs(z - complex(2 * row["X"] - 1, 1 - 2 * row["Y"])) < 1e-8
                    assert abs(z - row["visibility"] * np.exp(1j * float(phase))) < 1e-8
                    stationary = F((start - end) * n, 108)
                    if name == "return":
                        assert phase == stationary and row["visibility"] == 1
                    else:
                        extra, visibility = direct(n, bias)
                        assert phase == stationary + extra
                        assert abs(abs(z) - visibility) < 1e-8 and abs(z) < 0.999
