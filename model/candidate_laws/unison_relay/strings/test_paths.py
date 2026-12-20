"""Independent input audit and controls for the route comparison."""

import json
from math import log
import numpy as np
from ...unison_loom import balance
from ..echo.test_echo import compare
from ..exchange.test_exchange import raw
from . import add, read, runs


def test_paths():
    m = read.report()
    compare(m, json.loads((runs.HERE / "read.json").read_bytes()))
    assert m["runs"] == 166 and m["seals"] == 3320
    assert m["blind"]["tail"] < 0.01 and m["blind"]["correct"] == 79
    assert (
        min(m["log_vs"][k] for k in ("frozen", "longitudinal"))
        > log(100)
        > m["log_vs"]["linear"]
    )
    assert (
        m["closed_difference"]["corner"] == 1
        and m["closed_difference"]["off_at_2"] > 0.39
    )
    assert max(x["largest_shift_error"] for x in m["paths"]) < 1e-8
    assert [x["distance"] for x in m["paths"]] == [1, 2, 3, 4, 5, 5, 1]
    np.testing.assert_allclose(
        [x["longitudinal"] for x in m["paths"]],
        np.array([19, 27, 32, 34, 35, 35, 19]) / 360,
    )
    for x in m["paths"]:
        assert abs(x["initial"] - x["edges"] / 12) < 1e-10


def test_simple_reader():
    m = add.report()
    compare(m, json.loads((runs.HERE / "add.json").read_bytes()))
    assert m["correct"] == 80 and m["actual_log_vs_sum"] < log(100)
    assert m["errors"][0]["max_local"] < 1e-10
    assert m["errors"][-1]["max_local"] > 0.1


def test_raw_and_graph():
    # Recover actual current using both ends' words via the contact records.
    for (index, n, k, sign), (name, (i, t, h)) in zip(
        runs.cases(), runs.load(), strict=True
    ):
        assert index == name
        d = balance.design(i)[0]
        c = balance.loops(i, d)
        rng = np.random.default_rng([runs.SEED, n, 1])
        noise = [raw(rng) for _ in range(len(h))]
        lo, hi = np.array([r[0] for r in noise]).transpose(1, 0, 2)
        end = np.array([r[-1] for r in noise])
        np.testing.assert_allclose(
            (t["lo"] - t["hi"])[25:], (lo - hi)[25:], rtol=0, atol=1e-12
        )
        e = t["close"] - end
        np.testing.assert_allclose(
            ((t["lo"] + t["hi"] - lo - hi) / 2)[1:], e[:-1], rtol=0, atol=1e-12
        )
        q = np.zeros(20)
        p = runs.PATHS[k]
        q[[p[0], p[-1]]] = [sign, -sign]
        np.testing.assert_allclose(e[:25] @ d.T, np.tile(q, (25, 1)), atol=1e-10)
        # Independent grounded solve. No potential or charges are
        # passed to the observer's blind decision.
        voltage = np.r_[0, np.linalg.solve((d @ d.T)[1:, 1:], q[1:])]
        longitudinal = voltage @ d
        np.testing.assert_allclose(c.T @ longitudinal, 0, atol=1e-12)
        np.testing.assert_allclose(
            (e[:25] - longitudinal) @ longitudinal, 0, atol=1e-10
        )
        np.testing.assert_allclose(
            q @ voltage, np.array([19, 27, 32, 34, 35, 35, 19])[k] / 30, atol=1e-12
        )
        assert not set(i["faces"][14]) & (set(i["faces"][1]) | set(i["faces"][2]))


def test_spectrum():
    from . import modes

    r = modes.report()
    compare(r, json.loads((runs.HERE / "modes.json").read_bytes()))
    assert r["n"] == 48 and r["log_gain_lower"] > log(100)
    assert abs(r["common"]["best_grid"] - r["frequency"][0]) < 0.002
    t = np.arange(25)
    np.testing.assert_allclose(modes.series(np.pi), (-1.0) ** t * (2 * t + 1))
    for w in (0, 0.2, 1.5, 2.7):
        np.testing.assert_allclose(
            modes.series(w), np.cos((t + 0.5) * w) / np.cos(w / 2), atol=1e-11
        )
