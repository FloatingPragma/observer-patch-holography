"""Predict both rim payments from one receiver's four real contrasts per direction."""

from itertools import product
import json
from math import acos, asin, cos, sin
from pathlib import Path

import numpy as np

from ..receipts import same
from . import return_calibration, rim_phase as rim

RECEIPT = Path(__file__).with_suffix(".json")
# Contrast errors, not errors on each of the two probabilities.
EPS = 1e-6


def sign(table):
    # Rows are ready ticks 0, 1. Columns are reserve and round trip.
    det = float(np.linalg.det(table))
    if abs(det) <= EPS * np.sum(np.abs(table)) + 2 * EPS**2:
        raise ValueError("No resolved orientation")
    return 1 if det < 0 else -1


def phase(table, theta):
    """The positive-angle convention follows the probe's own return."""
    a, b = table[0]
    return complex(a, (b - cos(theta) * a) / sin(theta))


def recover(tables, references, theta):
    """Only contrasts, two unlabelled blanks and a magnitude calibration."""
    t = sign(tables[0])
    if t != sign(tables[1]):
        raise ValueError("The two directions disagree on orientation")
    blank, = [b for b in references if sign(b[0]) == t]
    assert sign(blank[1]) == t
    f, r, a, b = [phase(m, theta) for m in (*tables, *blank)]
    quotient = (f / a) / (r / b)
    grid = np.arange(-rim.LIMIT, rim.LIMIT + 1)
    candidates = np.exp(2j * theta * grid)
    error = abs(np.angle(quotient / candidates))
    i = int(np.argmin(error))
    gap = min(abs(np.angle(np.exp(2j * theta * k))) for k in range(1, len(grid)))
    radius = EPS / sin(theta / 2)
    margin = min(abs(v) for v in (f, r, a, b))
    if margin <= radius or error[i] + 4 * asin(radius / margin) >= gap / 2:
        raise ValueError("No unique work prediction at this resolution")
    n = int(grid[i])
    return dict(
        orientation=t, product=n, external=t * n, work=[24 + 2 * n, 24 - 2 * n],
        quotient_angle=float(np.angle(quotient)), min_amplitude=margin,
        gap=float(gap), angular_bound=4 * asin(radius / margin),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = rim.law.graph()
    c, dipole, _ = rim.certificate(graph)
    theta = abs(return_calibration.verify()["angle"])
    assert c @ c == 24
    rows = []
    controls = []
    for t in (-1, 1):
        for writer in rim.WRITERS:
            for s in (1,) if writer == "blank" else (1, -1):
                tables, rates, bills = [], [], []
                for direction in (1, -1):
                    def trial(axis, mark, tick):
                        p, _, row, _ = rim.history(
                            graph, writer, s, t, direction, axis, c, dipole,
                            mark=mark, tick=tick,
                        )
                        return float(p[0] - p[3]), row["match"], row["work"]

                    table, rate = np.zeros((2, 2)), np.zeros((2, 2))
                    work = set()
                    for tick, mark in product(range(2), repeat=2):
                        y, chance, bill = trial(0, mark, tick)
                        table[tick, mark], rate[tick, mark] = y, chance
                        work.add(bill)
                    bill, = work
                    tables.append(table.tolist())
                    rates.append(rate.tolist())
                    bills.append(bill)
                    if direction == 1 and writer in ("blank", "rewrite") and s == 1:
                        # Physically change the prepared quadrature. Neither
                        # imaginary input is seen by the payment decoder.
                        pair = []
                        for axis in (1, -1):
                            extra = []
                            for tick in (0, 1):
                                y, chance, w = trial(axis, False, tick)
                                assert abs(chance / rate[tick, 0] - 1) < 1e-10 and w == bill
                                extra.append(y)
                            pair.append(extra)
                        np.testing.assert_allclose(pair[0], -np.array(pair[1]), rtol=0, atol=1e-12)
                        z = table[:, 0] - 1j * np.array(pair[0])
                        np.testing.assert_allclose(
                            (z * np.exp(-1j * t * theta)).real, table[:, 1], atol=1e-12, rtol=0
                        )
                        controls.append(dict(
                            writer=writer, probe=t, plus_i=pair[0], minus_i=pair[1],
                            tick_angle=float(np.angle(z[1] / z[0])),
                        ))
                rows.append(dict(
                    writer=writer, source=s, probe=t, contrasts=tables, matches=rates,
                    paid=bills,
                ))

    blanks = [r["contrasts"] for r in rows if r["writer"] == "blank"]
    # Infer the magnitude again without the calibration, from the first
    # nontrivial comparison alone. The work decoder never gets this trial's bill.
    seed = next(r["contrasts"] for r in rows if r["writer"] == "short")
    ref, = [b for b in blanks if sign(b[0]) == sign(seed[0])]
    change = np.linalg.solve(ref[0], seed[0])
    assert abs(change[1, 0]) > 0.1
    inferred = acos((change[1, 1] - change[0, 0]) / (2 * change[1, 0]))
    assert abs(theta - inferred) < 1e-10
    external = {}
    for row in rows:
        data = row["contrasts"]
        result = recover(data, blanks[::-1], theta)
        assert result["work"] == recover(data, blanks, inferred)["work"]
        assert result["orientation"] == row["probe"] and row["paid"] == result["work"]
        key = (row["writer"], row["source"])
        assert external.setdefault(key, result["external"]) == result["external"]
        row["prediction"] = result
    assert external["rewrite", 1] == 10 and external["short", 1] == -2
    assert external["live", 1] == external["short", 1] and external["placed", 1] == 0
    assert all(abs(a["tick_angle"] + rim.law.BETA * rim.law.GAMMA) < 1e-11 for a in controls)
    return dict(
        theta=theta, from_short=inferred, tolerance=EPS, conjugate=controls, rows=rows,
        min_abs_det=min(abs(float(np.linalg.det(a))) for r in rows for a in r["contrasts"]),
    )


def verify():
    actual = collect()
    saved = json.loads(RECEIPT.read_text())
    if not same(actual, saved):
        raise ValueError("Phase or payment comparison changed")
    for a, b in zip(actual["rows"], saved["rows"], strict=True):
        np.testing.assert_allclose(a["matches"], b["matches"], rtol=1e-10, atol=0)
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
