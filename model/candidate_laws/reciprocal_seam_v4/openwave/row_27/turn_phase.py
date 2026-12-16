"""First coherent turns at 1 and 3, read only at holder 2 of 1235."""

import json
from math import pi
from pathlib import Path

import numpy as np

from ... import charts
from ..row_26 import charge_profile as cp


OUT = Path(__file__).with_suffix(".json")
LABELS = ("F", "R", "V0", "U")
QUARTERS = (0, 1, 2, -1)


def turn(k):
    """One matched booking. Opposite pairs cancel on the weak doublet."""
    u = np.eye(5, dtype=complex)
    for p, sign in [(0, 1), (3, 1), (1, -1), (2, -1)]:
        u = np.linalg.matrix_power(charts.pulse(p, sign * pi / 6), 3 * k) @ u
    np.testing.assert_allclose(u[3:], np.eye(5)[3:], atol=1e-14, rtol=0)
    return u[:3, :3]


def decode(rates):
    a, b, c, d = rates
    return ((a - c) + 1j * (d - b)) / 1.6


def inputs():
    return np.stack(
        [
            np.eye(20) / 20 + sign * x / scale
            for x, scale in zip(cp.directions(), (4096, 4096, 4096, 40), strict=True)
            for sign in (1, -1)
        ]
    )


def trials():
    sector, cal, initial, loc = cp.guide.open_guide(
        cp.guide.registration()["1235"], [3, 2], [1, 0]
    )
    assert len(cal) == 3
    gates = cp.guide.gates(sector)
    rho = inputs()

    def read(mat):
        return np.einsum("kij,ji->k", rho, mat)

    def step(y, i):
        return cp.guide.advance(gates[(i - 1) % 3], y)

    prefix = [initial]
    for i in range(1, 9):
        prefix.append(step(prefix[-1], i))
    home = (loc[:, 1] == 1)[:, None]
    out = {}
    ray = charts.booked_generators()[0, :3, :3]
    for j, first in [(1, 9), (3, 8)]:
        assert (min(2, j), max(2, j)) in cal[(first - 1) % 3]
        x = prefix[first - 1] * home
        launch = x.conj().T @ x
        ready = read(launch).real
        y = step(x, first)
        a = y * (loc[:, j - 1] == 1)[:, None]
        b = y - a
        for i in range(first + 1, first + 4):
            a, b = step(a, i), step(b, i)
            if i < first + 3:
                assert not np.any(a * home)
        a, b = a * home, b * home
        effects = [v.conj().T @ v for v in (a, b)]
        factors = []
        for e in effects:
            f = (np.trace(e) / np.trace(launch)).real
            np.testing.assert_allclose(e, f * launch, atol=1e-14, rtol=0)
            factors.append(float(f))
        mixed = b.conj().T @ a
        baseline = read(sum(effects)).real
        rates = np.stack(
            [
                baseline + 2 * read(np.trace(turn(k) @ ray) * mixed).real
                for k in QUARTERS
            ]
        )
        c = decode(rates)
        np.testing.assert_allclose(c, read(mixed), atol=1e-14, rtol=0)
        out["2" + str(j)] = dict(
            writes=[first - 1, first, first + 3],
            ready=ready.tolist(),
            via_and_stay_per_ready=factors,
            dephased=baseline.tolist(),
            joint=rates.tolist(),
            real=c.real.tolist(),
            imag=c.imag.tolist(),
            phase_change=np.angle(c[::2] / c[1::2]).tolist(),
            visibility=(0.8 * abs(c) / (baseline + 1.2 * c.real)).tolist(),
        )
    return out


def matched(data):
    """Select the same F,R,V0 lottery per sign, using readiness only."""

    def pairs(x):
        return np.asarray(x)[:6].reshape(3, 2)

    rows = [pairs(row["ready"]) @ [1, -1] for row in data.values()]
    weights = np.linalg.solve(np.vstack([*rows, np.ones(3)]), [0, 0, 1])
    assert weights.min() > 0
    answer = {}
    for edge, row in data.items():
        rates = np.array([weights @ pairs(x) for x in row["joint"]])
        c = decode(rates)
        answer[edge] = dict(
            ready=(weights @ pairs(row["ready"])).tolist(),
            joint=rates.tolist(),
            phase_change=float(np.angle(c[0] / c[1])),
            minimum_abs=float(min(abs(c))),
        )
    return dict(
        weights=weights.tolist(), delta_Q=float(sum(weights[:2]) / 1024), trials=answer
    )


def report():
    data = trials()
    return dict(
        manifest=json.loads(cp.guide.guide.OUT.read_text())["manifest"],
        settings=[name + sign for name in LABELS for sign in "+-"],
        quarter_turns=QUARTERS,
        trials=data,
        matched=matched(data),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
