"""Independent integer c2 calibration, exact sample ratios, and clock replay."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.test_stationary import (
    integer_pulse,
    elapsed,
)

HERE = Path(__file__).resolve().parent
LOG = json.loads((HERE / "readings.json").read_text())
SOURCE = json.loads((HERE.parent / "readings.json").read_text())
UNIT = SOURCE["scale"]


def runs():
    assert LOG["run"] == SOURCE["run"] and LOG["scale"] == UNIT
    assert len(LOG["rows"]) == 6
    for src, row in zip(SOURCE["rows"], LOG["rows"], strict=True):
        assert all(row[k] == src[k] for k in ("sender", "receiver", "loops", "echo"))
        i = int(row["receiver"] == 429)
        direct = integer_pulse(row["sender"])[:, i]
        blank = direct * row["loops"]
        blank[1:] += row["echo"] * direct[:-1]
        # Beam and blank both in half bins.
        a, b, c, d = np.array(src["four_means"]).transpose(2, 0, 1)
        yield src, row, i, 2 * blank, (a - b, c - d)


def test_both_thresholds():
    for src, row, _, blank, pair in runs():
        reference = blank[:, 0]
        j = next(
            j
            for j in range(1, len(blank) - 1)
            if reference[j - 1] < reference[j] > reference[j + 1]
        )
        assert abs(2 * row["rise_level"] - reference[j - 1]) <= 3
        for y, hit in zip(pair, row["hits"], strict=True):
            assert hit["start"] == np.flatnonzero(y[:, 0] > 2e-7 * UNIT)[0] == 6
            assert hit["stop"] == np.flatnonzero(y[:, 0] > 2 * row["rise_level"])[0]
            hand = hit["hand"]
            lo, hi = elapsed({"moved_and_quarter_turned": hand["banks"]}, 8192)
            assert (
                hand["radians"][0]
                <= lo
                < hit["stop"] - hit["start"]
                < hi
                <= hand["radians"][1]
            )
            assert hi - lo < 0.015
        a, b = row["hits"]
        assert a["stop"] + 1 == b["stop"]
        assert a["hand"]["radians"][1] < b["hand"]["radians"][0]
        c, d = src["threshold"]["hits"]
        assert c["stop"] == d["stop"] + 1
        assert c["hand"]["radians"][0] > d["hand"]["radians"][1]


def scan(samples, levels, sign):
    times = []
    for y, h in zip(samples.T, levels, strict=True):
        v = (2 * y - h) * sign
        n = next(i for i in range(len(v) - 1) if v[i] < 0 < v[i + 1])
        times.append(n + Q(int(-v[n]), int(v[n + 1] - v[n])))
    # First angular harmonic as sums over three diameters.
    a, b, c = [times[k] - times[k + 3] for k in (1, 2, 3)]
    return times[0], float(2 * a + b - c) + 1j * np.sqrt(3) * float(b + c)


def first_heights(y):
    return [
        next(b for a, b, c in zip(z, z[1:], z[2:]) if a < b > c and b > 0) for z in y.T
    ]


def test_gain_and_edges():
    for _, row, i, blank, pair in runs():
        for name in ("blank", "own"):
            for edge, sign in [("rise", 1), ("fall", -1)]:
                (t, a), (u, b) = [
                    scan(y, first_heights(blank if name == "blank" else y), sign)
                    for y in pair
                ]
                rec = row[name][edge]
                assert abs(float(t - u) - rec["lag"]) < 1e-10
                assert abs(np.angle(a / b, deg=True) - rec["turn_deg"]) < 1e-9
                direction = -1 if (name, edge) == ("blank", "rise") else 1
                assert direction * (t - u) > Q(1, 10000)
                for index, pilot in enumerate(
                    [(-1) ** i * integer_pulse("swap")[:, i], integer_pulse(0)[:, i]]
                ):
                    inward = -scan(pilot, [0] * 7, -1)[1]
                    delta = (a / abs(a) - b / abs(b)) * abs(inward) / inward
                    assert direction * delta.real > 4e-5
                    if index == 0:
                        assert abs(delta.real - rec["toward"]) < 1e-10
        assert row["own"]["fall"]["lag"] - row["own"]["rise"]["lag"] > 0.00037
