"""Compare the electric-only inversion with a separate normalized-field replay."""

from fractions import Fraction as F
import json

import pytest

from . import field_clock as fc


def test_replay_and_held_contact():
    actual = json.loads(json.dumps(fc.report()))
    saved = json.loads(fc.OUT.read_text())
    assert actual["step_ratio"] == "1"
    assert list(map(len, actual["boundaries"])) == [6, 6]
    for group in ("trials", "transferred"):
        for row, stored in zip(actual[group], saved[group], strict=True):
            ref = fc.bs.trial(row["t"], row.get("u", 0), True)
            assert ref["source_cost"] == ["0"] * 6
            for k in ("odd_read", "odd_prediction"):
                if k in row:
                    assert row[k] == pytest.approx(ref["odd"], abs=1e-12)
                    assert row.pop(k) == pytest.approx(stored.pop(k), abs=1e-12)
            assert row["delta3"] == ref["last"]
            if group == "trials":
                assert row["E"] == ref["BK"]
                assert row["held_E3"] == ref["BK"][-1]
                assert row["coefficients"] == ["1/9"] * 2
                assert row["field_step"] == "1/3" and row["retention"] == "1"
                assert row["left_b1"] == ref["raw_face_pairs"][0][0]
            else:
                assert row["read"] == str(row["u"]) and row["E3"] == "0"
    assert actual == saved
    assert [r["determinant"] for r in actual["trials"]] == ["527/9", "391"]
    assert [r["delta3_at_95_percent"] for r in actual["trials"]] == [
        "527/14220",
        "23/180",
    ]


def test_rescaling_and_precision():
    for t in (0, 2):
        p, labels, e, pairs, bk = fc.bs.prepare(t)
        labels[bk[0]] = 2
        g = p.chart
        z = [F()] * len(g.area)
        fc.bs.launch(p, labels, e, z, pairs)
        # Alter step and area units together throughout this patch.
        scale = F(7, 5)
        h = scale / 3
        flux = z.copy()
        for _ in range(3):
            ee = e.copy()
            for i, boundary in enumerate(g.boundary):
                flux[i] -= h * sum(e[d] for d in boundary)
                for d in boundary:
                    fc.bs.fr.outside.add(ee, d, h * flux[i] / (scale**2 * g.area[i]))
            e, z = fc.bs.fr.balance.step(g, (e, z))
            assert e == ee
            assert flux == [3 * scale * a * f for a, f in zip(g.area, z, strict=True)]

        links, curls, *_ = fc.readings(t, 0)
        (x, y), (u, v), (j, k) = curls
        inv = max(abs(v) + abs(y), abs(u) + abs(x)) / abs(u * y - x * v)
        assert inv < F(34, 100) and abs(j) + abs(k) <= 27
        for gain in (F(5, 7), F(6)):
            assert (
                fc.solve(
                    [gain * e for e in links[:3]],
                    [(gain * a, gain * b) for a, b in curls[:2]],
                )
                == (F(1, 9),) * 2
            )

    error = F(1, 100)
    residual = 4 + F(12, 9)
    assert 34 * residual / (100 - 34 * 12 * error) < 2
    assert residual + 2 * (27 + 12 * error) < 60
    assert F(10**6 + 18, 10**6 - 18) < (1 + F(19, 10**6)) ** 2
    with pytest.raises(ValueError):
        fc.solve([0, 1, 2], [(1, 2), (2, 4)])
