"""One terminal exchange fixes a phase invisible at every full sweep."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import line_vertex as lv

OUT = Path(__file__).with_suffix(".json")
N = 23
TRAIN = -1
TARGET = 0


def scan(shift):
    """Keep all ten words. Apply the supplied exchange at each possible odd stop."""
    m = lv.m
    s = m.sector(TARGET)
    a, b = m.pulse(s, 1), m.pulse(s, 0)
    if shift:
        both = np.array(s.fluxes)[:, 1] == s.fluxes[0][1] + 6
        local = np.exp(-1j * lv.SHIFT * both)
        a, b = local[:, None] * a, local.conj()[:, None] * b
    flight = b @ a
    join, route = m.pulse(s, 2), m.route(s, 1)
    occupied = np.array(s.words)[:, s.owners.index(1950)] == 5
    tag = np.where(occupied[:, None], m.X, 1)
    arm = tag * (join @ route @ (tag * join[:, :1]))
    terminal = join[s.swaps[2, 0]]

    def rates(v):
        amp = terminal @ (tag * (route @ join @ v))
        return np.rint(m.SCALE * abs(amp) ** 2).astype(int).tolist()

    rows = []
    for k in range(N):
        before = a @ np.linalg.matrix_power(flight, k) @ arm
        after = np.linalg.matrix_power(flight, N - k - 1) @ b
        rows.append(rates(after @ before[s.swaps[1]]))
    return [rates(arm), *rows]


def report():
    return dict(
        source_sha256=sha256(lv.OUT.read_bytes()).hexdigest(),
        holding_sha256=sha256(lv.m.j.v.GAPS.read_bytes()).hexdigest(),
        pulse_counts=[2 * k + 1 for k in range(N)],
        field=TARGET,
        scale=lv.m.SCALE,
        plain=scan(False),
        timing_control=scan(True),
    )


def read(panel, parked):
    harmonic = np.asarray(panel) @ (lv.m.X.conj() ** 3)
    return harmonic[1:] / harmonic[0] / parked ** (2 * N)


def bank(rows, f):
    return next(r for r in rows if r["field"] == f)


def train():
    old = json.loads(lv.OUT.read_bytes())
    returns = json.loads(lv.m.OUT.read_bytes())
    parked = lv.m.read(bank(returns["active"], TRAIN))[2]
    pilot = bank(old["pilot"], -3 - TRAIN)
    basis = lv.vectors(pilot, False, 1)[1]
    h = lv.actions(basis) + np.diag([-np.angle(parked), 0, 0])
    rows = [bank(old["active"], TRAIN), old["shift"]]
    local = [lv.vectors(row, True, parked)[2][1, 4] for row in rows]
    return h, parked, local


def detuning(f):
    # Independent holding comparison, in the calibrated exchange branch.
    clock = bank(json.loads(lv.m.j.v.GAPS.read_bytes())["panels"], f)
    gap = np.mean(clock["reading"]["clock_gap"])
    return np.sign(0.5 - clock["local"][1]) * np.sqrt(gap * (np.pi + gap))


def coefficients(h, n):
    a, b = (expm(-1j * v) for v in h)
    u = b @ a
    out = []
    for k in range(n):
        before = a @ np.linalg.matrix_power(u, k)[:, 2]
        after = np.linalg.matrix_power(u, n - k - 1)[2] @ b
        out.append([after[0] * before[1], after[1] * before[0], after[2] * before[2]])
    return np.asarray(out)


def invert(abc, value):
    a, b, c = abc
    d = value - c
    return (a.conjugate() * d - b * d.conjugate()) / (abs(a) ** 2 - abs(b) ** 2)


def predict(abc, z):
    return abc @ np.array([z, z.conjugate(), 1])


def prospective(h):
    held = h + np.diag([0, detuning(TRAIN) - detuning(TARGET), 0])
    a, b = (expm(-1j * v) for v in held)
    lines = np.sort(-np.angle(np.linalg.eigvals(b @ a)))
    bins = np.rint(N * np.diff(lines) / (2 * np.pi)).astype(int)
    return bins, coefficients(held, N)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
