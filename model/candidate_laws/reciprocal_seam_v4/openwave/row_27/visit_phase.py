"""Recover relative active and idle electric exposures at fixed 1235 contacts."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import charts
from ..row_26 import charge_profile as cp

OUT = Path(__file__).with_suffix(".json")
SEATS = "123456X"
ACTIVE = {6: ["21"], 7: ["X3", "45"], 8: ["56", "32"], 9: ["21", "34"]}
IDLE = {7: ["21"], 8: ["X4", "41", "X1"], 9: ["56"]}
ROUTE = {"X4": "X34", "41": "4321", "X1": "X321"}
ARMS = [k + s for k in ("F", "R", "V0", "U") for s in ("+", "-")]


def inputs():
    return np.stack(
        [
            np.eye(20) / 20 + sign * d / denom
            for d, denom in zip(cp.directions(), (4096, 4096, 4096, 40), strict=True)
            for sign in (1, -1)
        ]
    )


def apparatus():
    sheet = cp.guide.registration()["1235"]
    s, cal, start, labels = cp.guide.open_guide(sheet, [3], [1], field=0)
    edges = {
        frozenset(SEATS[i - 1] + SEATS[j - 1]): s.swaps[k]
        for layer, ids in zip(cal, s.layers, strict=True)
        for (i, j), k in zip(layer, ids, strict=True)
    }
    for t in IDLE:
        assert {
            frozenset(SEATS[i - 1] + SEATS[j - 1]) for i, j in cal[(t - 1) % 3]
        } == set(map(frozenset, ACTIVE[t]))
        assert set("".join(IDLE[t])).isdisjoint("".join(ACTIVE[t]))
    return s, start, labels, edges


def trials(labels, edges, link, state, rho):
    """One stop on separate copies. Keep signed scores per launch, misses zero."""
    i, j = map(SEATS.index, link)
    left = np.flatnonzero(labels[:, i] == 1)
    right = left
    path = ROUTE.get(link, link)
    step = [path[k : k + 2] for k in range(len(path) - 1)]
    for e in step + step[-2::-1]:
        right = edges[frozenset(e)][right]
    assert np.all(labels[right, j] == 1)
    u, v = state[left], state[right]

    def rate(y):
        return np.einsum("ij,bji->b", y.conj().T @ y, rho).real

    rows = [rate(u) - rate(v)]
    for other in (0, 4):
        mask = labels[left, j] == other
        for theta in (pi / 6, -pi / 6):
            pulse = charts.pulse(3, theta) @ charts.pulse(0, theta)
            a = u[mask] * (pulse[3, 3] if other else 1)
            b = v[mask] * pulse[0, 0]
            rows.append((rate(a + b) - rate(a - b)) / 2)
    return np.stack(rows, axis=-1)


def quadratures(rows):
    z, a, b, c, d = np.moveaxis(rows, -1, 0)
    return (a + b) / sqrt(3) + c + d, b - a + (d - c) / sqrt(3), z


def actions(before, after):
    x, y, z = quadratures(before)
    u, v, w = quadratures(after)
    t = np.stack((z - w, u - x), axis=-1) / (y + v)[..., None]
    n = np.linalg.norm(t, axis=-1)
    return t * (np.arctan(n) / n)[..., None]


def coherence(rows):
    x, y, _ = quadratures(rows)
    return x + 1j * y


def readout(stretch=1.0, extra=0.0):
    """Controls scale write 7 or add an unmatched phase price at 4 on write 8."""
    s, a, labels, edges = apparatus()
    gates = cp.guide.gates(s)
    rho = inputs()
    rows = {}
    for t in range(1, 10):
        i = (t - 1) % 3
        old = a
        if (t == 7 and stretch != 1) or (t == 8 and extra != 0):
            h = s._generator(s.layers[i])
            if t == 8:
                h += extra * np.diag(labels[:, 3] == 1)
            a = expm(-1j * h * (stretch if t == 7 else 1)) @ a
        else:
            a = cp.guide.advance(gates[i], a)
        if t in ACTIVE:
            for e in ACTIVE[t] + IDLE.get(t, []):
                rows[t, e] = [trials(labels, edges, e, x, rho) for x in (old, a)]
    return rows


def infer(rows):
    gate = {(t, e): actions(*rows[t, e]) for t in ACTIVE for e in ACTIVE[t]}
    wait = {}
    for t in IDLE:
        for e in IDLE[t]:
            a, b = map(coherence, rows[t, e])
            wait[e] = -np.angle(b / a)
    r = wait["21"] / (2 * gate[9, "21"][:, 1])
    s = wait["56"] / (2 * gate[8, "56"][:, 1])
    predict = 2 * (gate[7, "X3"][:, 1] / r + gate[9, "34"][:, 1]) / s
    return gate, wait, np.column_stack((r, s, predict, wait["X4"]))


def report():
    rows = readout()
    gate, wait, clock = infer(rows)
    phases = {}
    for key in ((7, "45"), (8, "X4")):
        z = coherence(rows[key][0])
        phases[str(key[0]) + key[1]] = np.angle(z[::2] / z[1::2]).tolist()
    active = min(np.min(abs(sum(quadratures(a)[1] for a in rows[key]))) for key in gate)
    idle = min(
        np.min(abs(coherence(a))) for t in IDLE for e in IDLE[t] for a in rows[t, e]
    )
    return dict(
        manifest=json.loads(cp.OUT.read_text())["manifest"],
        arms=ARMS,
        settings="write followed by ordered pair. Before and after, arm, Z then + and - swap means by partner 0 and 4",
        records={str(t) + e: np.asarray(v).tolist() for (t, e), v in rows.items()},
        incident_phase_change=phases,
        minimum_active=float(active),
        minimum_idle=float(idle),
        actions={str(t) + e: np.round(v, 12).tolist() for (t, e), v in gate.items()},
        wait_phases={str(t): np.round(x, 12).tolist() for t, x in wait.items()},
        clock_columns=["7/9", "9/8", "X4 predicted", "X4 observed"],
        control_first_arm={
            k: infer(readout(**opt))[2][0].tolist()
            for k, opt in (
                ("longer", dict(stretch=1.125)),
                ("extra", dict(extra=0.002)),
            )
        },
        clock=clock.tolist(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
