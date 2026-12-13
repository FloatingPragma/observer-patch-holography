"""Independent neutral-order calibration on the issuer's three-position path."""

import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
import pytest

from . import neutral_order as study
from ...runner import check

DATA = json.loads(Path(study.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(study.read(), DATA)
    assert DATA["by_count"] == {"3": 143936, "4": 20656}
    assert DATA["positive"] == 102962 and DATA["negative"] == 61630
    assert DATA["manifest_sha256"] == (
        "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    for name, row in DATA["panels"].items():
        assert row["count"] == (4 if name in ("panel_02", "panel_03") else 3)
        assert abs(row["inferred_odd_weight"] - 0.5) < 1e-12
        assert abs(row["phase_inferred_weight"] - 0.25) < 1e-12
        for sharp, even, odd, *_ in row["earlier"]:
            with pytest.raises(ValueError, match="No resolved"):
                study.infer(sharp, even, odd)


def test_independent_rotations():
    # Position-only reduction. The idle leaf adds -i only in the odd branch.
    iv = MPIntervalContext()
    iv.dps = 40
    g = iv.pi / 4
    raw = (study.long.HERE / "long_13952.json").read_bytes()
    for name, t in json.loads(raw)["panels"].items():
        at = int(t["charge_A"] == 0)  # A=0, H=1, B=2
        offsets = [t["write_AH"] - 3 * at, t["gate_reference"]]
        price = [iv.mpf(0), *[iv.mpf(6 * i + 9) / 108 for i in offsets]]
        order = [1, 2] if t["birth_first"] else [2, 1]
        row = DATA["panels"][name]
        j = row["count"]
        values = []
        signs = []
        for idle in (1, -iv.j):
            v = [iv.mpc(int(at == i)) for i in range(3)]
            rates = [abs(v[0]) ** 2]
            for n in range(5):
                i = order[n % 2]
                d = price[i] / 2
                w = iv.sqrt(g * g + d * d)
                phase = iv.exp(-iv.j * (g + d))
                b = iv.cos(w) + iv.j * d * iv.sin(w) / w
                reverse = iv.cos(w) - iv.j * d * iv.sin(w) / w
                hop = iv.j * g * iv.sin(w) / w
                v[0], v[i] = (
                    phase * (b * v[0] + hop * v[i]),
                    phase * (hop * v[0] + reverse * v[i]),
                )
                v[3 - i] *= idle * iv.exp(-iv.j * price[3 - i])
                rates.append(abs(v[0]) ** 2)
                if n + 1 == j - 1:
                    signs.append(abs(v[0] - v[3 - i]) ** 2 / 2)
            values.append(rates)
        a, b = values
        for n in range(j):
            assert abs(a[n] - b[n]) < iv.mpf("1e-30")
        sign = (1 - 2 * at) * price[order[(j - 3) % 2]]
        difference = (b[j] - a[j]) / 2
        assert difference * sign > 0
        assert abs(difference) > iv.mpf(".0129399")
        assert abs(difference - row["predicted_sharp_minus_even"]) < 1e-13
        assert abs(a[j] - row["even"]) < 1e-13
        assert abs(b[j] - row["odd"]) < 1e-13
        assert iv.mpf(".00534") < abs(a[5] - b[5]) < iv.mpf(".107")
        assert abs((3 * a[5] + b[5]) / 4 - row["phase_predicted_at_five"]) < 1e-13
        assert (1 - 2 * at) * (signs[0] - signs[1]) > iv.mpf(".49470")
        readings = link_signs(t, j - 1)
        for observed, expected in zip(readings[:2], signs, strict=True):
            assert abs(expected - observed) < 1e-13
        assert abs(readings[2] - sum(readings[:2]) / 2) < 1e-13


def link_signs(t, count):
    """Joint lower-on-link and odd sign. A lower on the third holder is a miss."""
    order = 1 if t["birth_first"] else -1
    label = 5 if t["charge_A"] else 4
    s = study.Sector(
        ((0, 1), (0, 2))[::order],
        {0: label, 1: 9 - label, 2: 0},
        (t["write_AH"], t["gate_reference"])[::order],
    )
    j = count % 2
    away = 3 - s.edges[j][1]
    keep = np.array(s.words)[:, away] != 5
    assert np.array_equal(keep[s.swaps[j]], keep)
    left = s.launch()
    other = next(
        i for i, w in enumerate(s.words) if i and w.index(5) == s.initial.index(5)
    )
    right = np.eye(6)[other]
    results = []
    for v in ((left + right) / np.sqrt(2), (left - right) / np.sqrt(2), left):
        z = s.evolve(count, v)
        results.append(float(np.linalg.norm((z - z[s.swaps[j]])[keep]) ** 2 / 4))
    return results


def test_mirror_and_resolution():
    x, y = [DATA["panels"][f"panel_{i:02d}"] for i in (0, 10)]
    assert abs(x["sharp"] - y["sharp"]) < 1e-13
    assert abs(x["even"] - y["odd"]) < 1e-13
    assert abs(x["even"] - y["even"]) > 0.0885
    eps = 1e-4
    error = 2 * eps / (2 * 0.0129399 - 2 * eps)
    assert error < 0.0078
    assert 2 * eps + (0.107 + 2 * eps) * error < 0.00104
