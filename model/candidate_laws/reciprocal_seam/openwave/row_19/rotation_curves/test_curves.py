"""Planted curves, an independent LP and a fixed-column catalogue cross-check."""

import csv
import json
from collections import Counter, defaultdict
from math import exp, isclose, pi, sqrt
import subprocess
import sys

import numpy as np
from scipy.optimize import linprog

from model.candidate_laws.reciprocal_seam.openwave.row_19.rotation_curves import (
    curves as c,
)


def test_monotone_and_decreasing_gain_are_separate():
    # Same radius units in each exercise. The first pair reverses the ordering,
    # the second requires rising gain, the last admits a constant total.
    one = c.Ring(100, 100, 0, (1, 1, 0))
    reverse = c.Ring(200, 300, 0, (1, 1, 0))
    steep = c.Ring(300, 500, 0, (6, 6, 0))
    flat = c.Ring(400, 200, 0, (2, 2, 0))
    assert not c.solve([one, reverse], 0, 0, True)[1]
    assert c.solve([one, steep], 0, 0, True)[1]
    assert not c.solve([one, steep], 0, 0)[1]
    assert c.solve([one, flat], 0, 0)[1]
    assert c.solve([one, reverse], 0, 3)[1]
    assert not c.solve([one, c.Ring(200, 20, 5, (-1, 0, 0))], 5, 0)[1]


def test_no_common_mixture_even_when_each_pair_works():
    # The highest reading must come from the balanced input. It cannot exceed
    # both 3g and 3d. All three inputs can individually be positive.
    rings = [
        c.Ring(100, 300, 0, (1, 1, 0)),
        c.Ring(100, 100, 0, (3, 0, 0)),
        c.Ring(100, 100, 0, (0, 3, 0)),
    ]
    for i in range(3):
        assert c.solve(rings[:i] + rings[i + 1 :], 0, 0, True)[1]
    assert not c.solve(rings, 0, 0, True)[1]


def test_retention_discriminates():
    scale, _ = c.calibration()
    p = c.forecasts(1, scale * c.KPC / 1e6, scale)
    assert isclose((p["retention"] / p["baryons"]) ** 2, 1 + exp(-1))
    assert p["unscreened"] > p["retention"] > p["baryons"]
    assert c.forecasts(1, -1, scale) is None


def inputs():
    # Parse the original fixed-width fields independently of the producer.
    table = defaultdict(list)
    for row in (c.DATA / "table2.dat").read_text().splitlines():
        table[row[:11].strip()].append(
            [
                float(row[start:end])
                for start, end in [
                    (19, 25),
                    (26, 32),
                    (33, 38),
                    (39, 45),
                    (46, 52),
                    (53, 59),
                ]
            ]
        )
    return table


def test_ring_predictions_and_selections():
    scale = 299792458**2 / sqrt(pi * 20 * 4**202 * 1.6309682414 * (1.616255e-35) ** 2)
    selected = {
        s.split()[0]
        for s in (c.DATA / "table1.dat").read_text().splitlines()
        if int(s.split()[17]) <= 2 and float(s.split()[5]) >= 30
    }
    with (c.HERE / "rings.csv").open() as f:
        output = list(csv.DictReader(f))
    assert len(output) == 3391
    assert len(selected) == 153
    table = inputs()
    counts = Counter()
    for row in output:
        name = row["galaxy"]
        r, v, e, gas, disk, bulge = table[name].pop(0)
        assert (
            float(row["radius_kpc"]),
            float(row["speed_km_s"]),
            float(row["error_km_s"]),
        ) == (r, v, e)
        b = gas * abs(gas) + 0.5 * disk**2 + 0.7 * bulge**2
        if b <= 0:
            assert row["selection"] == "outward_baryons" and not row["retention_km_s"]
            continue
        assert (row["selection"] == "selected") == (name in selected)
        R = 3.085677581491367e13 * r
        expected = sqrt(b + sqrt(R * scale * b) * exp(-b / (R * scale)))
        assert abs(float(row["retention_km_s"]) - expected) <= 5.01e-7
        if name in selected:
            counts[name] += abs(expected - v) > 5 * e
    assert sum(counts.values()) == 3166 - 2247
    assert sum(x == 0 for x in counts.values()) == 64
    assert not any(table.values())


def lp(rows, k, extra, order_only):
    """Maximize a strict slack with normalized weights. Inputs are km/s and kpc."""
    r, v, dv, *columns = np.asarray(rows).T
    acc = np.asarray(columns).T
    acc = acc * abs(acc) / r[:, None]
    low = np.maximum(0, v - k * dv - extra) ** 2 / r
    high = (v + k * dv + extra) ** 2 / r
    i, j = np.nonzero(low[:, None] > high[None, :])
    if order_only:
        diff = acc[i] - acc[j]
    else:
        diff = acc[i] - acc[j] * (low[i] / high[j])[:, None]
    a = np.vstack((acc, diff))
    a /= np.maximum(1, np.abs(a).max(axis=1))[:, None]
    margins = np.ones(len(a))
    if not order_only:
        margins[len(r) :] = 0
    result = linprog(
        [0, 0, 0, -1],
        A_ub=np.column_stack((-a, margins)),
        b_ub=np.zeros(len(a)),
        A_eq=[[1, 1, 1, 0]],
        b_eq=[1],
        bounds=[(0, None)] * 3 + [(0, 1)],
        method="highs",
    )
    assert result.status in (0, 2)
    return result.success and result.x[3] > 1e-8


def test_compare_exact_clipping_to_linear_programs():
    cases = json.loads((c.HERE / "results.json").read_text())["shape"]
    table = inputs()
    for width, report in cases.items():
        k, extra = map(int, width.split("e+"))
        for name, decision in report["galaxies"].items():
            rows = [
                a
                for a in table[name]
                if a[3] * abs(a[3]) + 0.5 * a[4] ** 2 + 0.7 * a[5] ** 2 > 0
            ]
            for ordered, col in [(True, "order_weights"), (False, "weights")]:
                assert lp(rows, k, extra, ordered) == bool(decision[col]), (
                    name,
                    width,
                    col,
                )


def test_coverage_gate_is_distinct_from_replay():
    result = subprocess.run(
        [sys.executable, str(c.HERE / "curves.py"), "--require-coverage"],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 1
    assert "misses selected rings" in result.stderr
