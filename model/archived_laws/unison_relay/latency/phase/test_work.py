"""Check the finite work comparison and the independent single-arm reader."""

import json
import numpy as np
from ....unison_loom import connection
from ....unison_reply import front
from ...echo.test_echo import compare
from . import exposures, fresh, meter, remote, runs, work


def saved(name):
    return json.loads((runs.HERE / f"{name}.json").read_bytes())


def step(arm):
    """Independent diagonalization using the full matrix implementation."""
    i, t, h = arm
    mesh = connection.Mesh(i)
    m = front.field.layout(i)
    U = runs.wake.heat.decode(m, (t["lo"][0] - t["hi"][0]) / np.sqrt(12))
    E = np.zeros_like(U)
    gains = front._gains(m, front._words(i)[:3], t["lab"][:3])
    for g in gains[:2]:
        U, E = mesh.step(U, E, g)
    V, F = mesh.step(U, E, gains[2])

    def stagger(links, level):
        loop = mesh.loops(links).trace(axis1=1, axis2=2).real
        return (
            np.vdot(level, level).real / 10
            + 6 / 25 * (5 - loop).sum()
            - np.vdot(level, mesh.force(links)).real / 30
        )

    first = E + gains[2][:, None, None] * connection.Y
    return np.array(
        [
            stagger(V, F) - stagger(U, E),
            (np.vdot(first, first) - np.vdot(E, E)).real / 10,
            np.vdot((E + F) / 2, gains[2][:, None, None] * connection.Y).real / 5,
        ]
    )


def test_mixed_contrast():
    r = work.report()
    compare(r, saved("work"))
    for case in r["settings"].values():
        assert case["third"]["joint"] == []
        assert case["fourth"]["joint"]
    assert all(
        lo <= 0 <= hi
        for lo, hi in (rows[2] for rows in r["settings"]["small"]["contrasts"].values())
    )
    large = r["settings"]["large"]
    assert large["third"]["phase"] == [0, 3, 4, 7, 8]
    assert large["third"]["offer"] == [5, 9, 12, 14, 18, 19]
    c = large["contrasts"]
    assert c["field"][2][1] < -4 * 0.00478
    assert c["staggered"][2][1] < -4 * 0.000467
    assert np.allclose(c["staggered"][2], c["remainder"][2], atol=1e-11, rtol=0)
    for k in ("midpoint", "kinetic", "source_first"):
        assert c[k][2][0] <= 0 <= c[k][2][1]
    a, b = [arm for key, arm in fresh.load() if key in ("11-0", "11-2")]
    x, y = [arm for key, arm in remote.load() if key.startswith("large-")]
    alt = np.array([step(b) - step(a), step(y) - step(x)])
    for values, k in zip(alt.T, ("staggered", "source_first", "midpoint"), strict=True):
        for v, (lo, hi) in zip(values, c[k][:2], strict=True):
            assert lo - 1e-11 <= v <= hi + 1e-11


def test_independent_work_meter():
    r = meter.report()
    compare(r, saved("meter"))
    rows = r["rows"]
    assert list(rows) == [f"{k}-0" for k in range(96, 160)]
    assert sum(row["writes"] for row in rows.values()) == 747
    for k, x in r["summary"].items():
        lo, hi = x["interval"]
        assert lo < x["prediction"] < hi and abs(x["deviations"]) < 3
        assert (lo < 0) == (k == "kinetic")
    for name, (i, t, h) in exposures.load():
        m = front.field.layout(i)
        f = front._gains(m, front._words(i)[:3], t["lab"][:3])[2]
        assert rows[name]["gains"] == f[[3, 27]].tolist()
        reading = t["close"][2] - f
        assert abs(rows[name]["kinetic"] - (reading[3] - reading[27]) / 6) < 1e-12
