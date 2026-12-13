"""Independent tests of the loading and exchange controls."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import band_control as b

SAVED = json.loads(Path(b.__file__).with_suffix(".json").read_bytes())


def test_direct_contacts_and_contrast():
    rng = np.random.default_rng(143)
    initial = np.triu(rng.normal(size=(200, 200)) + 1j * rng.normal(size=(200, 200)), 1)
    initial /= np.linalg.norm(initial)
    order = [99, 0, 103]
    for u in (0, 1, -1):
        f = 8 * u * b.m.c.CHI
        x = initial.copy()
        y = x.copy()
        b.visit(x, order, f)
        b.m.c.visit(y, order, f)
        if not u:
            np.testing.assert_allclose(x + x.T, y + y.T, atol=1e-15, rtol=0)
        for i in order:
            a = np.diag([f * (i >= 100), f * (i + 1 >= 100)]) + np.pi / 2 * np.array(
                [[1, -1], [-1, 1]]
            )
            expected = expm(-1j * a) @ np.array([0, initial[i, i + 1]])
            np.testing.assert_allclose(
                [x[i + 1, i], x[i, i + 1]], expected, atol=1e-15, rtol=0
            )
    assert (
        abs(
            b.quarter(np.triu(x, 1), np.triu(x.T, 1))
            - 0.5
            - np.vdot(np.triu(x, 1), np.triu(x.T, 1)).imag
        )
        < 1e-14
    )


def test_reset_and_hidden_settings():
    rows = SAVED["runs"]
    assert len(rows) == 24
    for row in rows:
        for key in ["stop415", "stop400"]:
            data = row[key]
            if row["full"]:
                assert max(data["bands"]) < 0.498 and data["all_pairs"] < 0.45
            else:
                assert min(data["bands"]) > 0.502 and data["all_pairs"] > 0.55
            if row["d"] == 25 / 24:
                if row["u"]:
                    assert data["even"] > 0.0481
                else:
                    assert data["even"] < 0.0463
            if row["u"] == 0 and row["full"]:
                baseline = next(
                    x
                    for x in rows
                    if x["u"] == 0
                    and not x["full"]
                    and x["meter"] == row["meter"]
                    and x["d"] == row["d"]
                )
                assert abs(baseline[key]["even"] - data["even"]) < 1e-12
    held = [x["stop400"] for x in rows]
    assert min(abs(p - 0.5) for r in held for p in r["bands"]) > 0.00336
    assert min(abs(r["all_pairs"] - 0.5) for r in held) > 0.0972


def test_replay():
    check(b.read(), SAVED)
