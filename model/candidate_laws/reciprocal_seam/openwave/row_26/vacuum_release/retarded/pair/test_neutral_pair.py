"""Infer the two-contact response only from the recorded calibrations and means."""

from fractions import Fraction
import json
from math import cos, sin, sinh
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUN = json.loads((HERE / "readings.json").read_text())
ROWS = RUN["rows"]
SCALE = RUN["scale"]
PILOT = list(map(Fraction, RUN["pilot"]))


def contrast(row, n, i, j):
    lower, upper = row["probe_bins"][n][i][j]
    return (upper - lower) / (2 * SCALE)


def test_causal_front_and_missing_phase():
    assert RUN["unit"] == 18 and RUN["signs"] == [-1, 1]
    assert len(PILOT) == 25 and not any(PILOT[:7])
    assert PILOT[7] == Fraction(-10, 9**7)
    L = RUN["longitudinal"]
    for n, w in enumerate(RUN["W"]):
        assert abs(w + n * L / 108 - float(sum(PILOT[:n])) / 108) < 2e-15
    for key, row in ROWS.items():
        assert all(abs(contrast(row, n, 1, 1)) < 1e-13 for n in range(8))
        if key != "0_4":
            assert contrast(row, 8, 1, 1) > 2e-12
            assert contrast(row, 13, 1, 1) > 0 > contrast(row, 14, 1, 1)
    # Losing the cross term in the minimum-field phase produces an
    # apparently advanced response at B, resolvable with the reported bins.
    ref = ROWS["4_4"]
    v = sum(plus - minus for minus, plus in ref["potentials"]) / 4
    early = (
        -ref["gaps"][0]
        * ref["gaps"][1]
        * cos(2 * v)
        * sinh(16 * RUN["D"][1])
        * sin(16 * RUN["W"][1])
        / 2
    )
    assert early < -1.2e-6 and abs(contrast(ref, 1, 1, 1)) < 1e-13


def test_forecast_from_local_bins_and_unit_pilot():
    for name, row in ROWS.items():
        q, p = map(int, name.split("_"))
        v = sum(end - start for start, end in row["potentials"]) / 4
        (ll, lr), (rl, rr) = row["potentials"]
        assert abs((ll - lr - rl + rr) / 4 - q * p * RUN["longitudinal"] / 216) < 2e-15
        A, B = row["local_bins"]
        assert (
            max(
                abs((odd - even) / SCALE - gap)
                for (odd, even), gap in zip((A, B), row["gaps"])
            )
            < 2e-13
        )
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                x, y = 1 - 2 * a / SCALE, 1 - 2 * b / SCALE
                assert abs(row["probe_bins"][0][i][j][0] - b) <= 1
                for n, D in enumerate(RUN["D"]):
                    R = float(sum(PILOT[:n])) / 108
                    expected = (
                        -x * y * cos(2 * n * v) * sinh(q * p * D) * sin(q * p * R) / 2
                    )
                    assert abs(expected - contrast(row, n, i, j)) < 5.1e-14
                    if i == j == 1 and n == RUN["held"]:
                        assert abs(expected - row["held_positive"]) < 1e-14


def test_fixed_work_and_fixed_sharp_stock_probabilities():
    writes, colours = ROWS["4_4"], ROWS["0_4"]
    words = RUN["settings"][0]["minus"]
    assert set(words["4"]) == set(words["0"])
    assert sorted(words["4"].values()) == sorted(words["0"].values()) == [1, 2, 3, 5]
    # In each block only the relative sign changes. Within either comparison
    # the two sharp material alternatives each have unconditional weight 1/4.
    F = Fraction(writes["local_bins"][0][0] - writes["local_bins"][0][1], SCALE)
    assert 0.96 < float(F) < 0.97

    def mixture(r, a, b):
        return ((1 + r) * a[1] + (1 - r) * a[0] + sum(b)) / 4

    def work(a, b, r):
        return mixture(Fraction(r), a["local_bins"][0], b["local_bins"][0]) / SCALE

    def signal(a, b, r, n):
        x, y = ([contrast(z, n, i, 1) for i in (0, 1)] for z in (a, b))
        return mixture(r, x, y)

    for sign in (-1, 1):
        assert work(writes, colours, sign) == work(colours, writes, sign * F)
    assert (
        abs(work(writes, colours, -1) - work(writes, colours, 1) - 0.480537173758)
        < 1e-12
    )
    for n in range(len(PILOT)):
        assert (
            abs(signal(colours, writes, -F, n) - signal(colours, writes, F, n)) < 1e-13
        )
    n = RUN["held"]
    assert signal(writes, colours, -1, n) - signal(writes, colours, 1, n) > 1.82e-6
