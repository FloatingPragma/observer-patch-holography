"""Test angular coverage and energy bounds including rejected controls."""

import json
from pathlib import Path
import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk import (
    calibrate,
)

HERE = Path(__file__).resolve().parent


def test_full_support_and_transfer():
    pytest.importorskip("flint")
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk import (
        support as s,
    )

    for r in (4, 6, 8, 12, 16):
        by_group = s.d.axes(r)
        points = {p: i for i, p in enumerate(z for g in by_group for z in g)}
        rows = []
        for ell, parity in s.SPLIT:
            vectors = s.basis(r, ell, parity)
            for v in vectors:
                row = np.zeros(len(points), int)
                for (x, y), a in v.items():
                    row[points[x, y]] = a
                    assert v.get((y, x), 0) == parity * a
                rows.append(row)
            if ell in (1, 2) and parity == 1:
                # R-R^-1 maps the even block onto the odd one. It squares
                # to -3I and preserves each radial support.
                for v in vectors:
                    for x, y in points:
                        assert v.get((-y, x + y), 0) + v.get((x + y, -x), 0) == (
                            3 - 2 * ell
                        ) * v.get((x, y), 0)
        M = np.array(rows)
        assert M.shape == (len(points),) * 2
        G = M @ M.T
        assert np.all(np.diag(G) > 0)
        np.testing.assert_array_equal(G, np.diag(np.diag(G)))
        if r == 4:
            assert len(M) == 61


def test_all_stream_bounds_and_controls():
    for wide in (False, True):
        data = json.loads(
            (HERE / ("wider.json" if wide else "support.json")).read_text()
        )
        for table in data.values():
            assert (
                sum(
                    rec["size"] * (2 if key[0] in "12" else 1)
                    for key, rec in table.items()
                )
                == 61
            )
            maxloss = 0
            for row in table.values():
                for mode in ("local", "phase"):
                    z = row[mode]
                    lower, upper = [s["estimate"] for s in z["ends"]]
                    assert 0 <= lower - z["lower"] < 3.0e-6
                    assert 0 <= z["upper"] - upper < 3.0e-6
                maxloss = max(
                    maxloss, 1 - row["phase"]["lower"], row["phase"]["upper"] - 1
                )
            if wide:
                assert maxloss < 0.035
            else:
                assert 0.057 < maxloss < 0.058
            assert (
                max(rec["local"]["ends"][1]["estimate"] for rec in table.values())
                > 1.18
            )


def test_independent_frequency():
    n = 192
    lam, theta, gain, v = calibrate.calibration(n)
    u, w = 23, 7
    m = lam[u, w]
    step = np.array([[1 - m / 9, 1 / 3], [-m / 3, 1]])
    np.testing.assert_allclose(np.angle(np.linalg.eigvals(step)[0]), theta[u, w])
    np.testing.assert_allclose(
        np.arccos(np.trace(step) / 2) / np.sqrt(1 - (np.trace(step) / 2) ** 2),
        gain[u, w],
    )
    assert 0.98 < v[1, 0] < 1
    rates = calibrate.run()["384"]
    errors = [
        abs(v["receiver_over_phase"] - 1)
        for row in rates.values()
        for v in row.values()
    ]
    assert len(errors) == 65 and max(errors) < 0.011
