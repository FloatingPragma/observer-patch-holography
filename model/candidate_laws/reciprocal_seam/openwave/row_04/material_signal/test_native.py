"""Time-domain replay with no spectator report and only the two signed axes."""

import json
import numpy as np
from . import native as n


def test_replay():
    d = json.loads(n.OUT.read_bytes())
    n.check(n.run(), d, n.TOL)
    assert d["original"][1]["selected"] is None
    assert d["original"][1]["earlier_best"]["bound"] < 0.8 * n.U
    for row in d["refined"]:
        u = row["selected"]
        assert u["bound"] > 0.8 * n.U and row["earlier_best"]["bound"] < 0.8 * n.U
        assert u["axes"] == [2, 1]
        for out in u["reports"]:
            assert out["observed"] >= u["bound"]
            assert out["mean"] > 0.926 * n.U
            assert max(out["no_message"], out["no_mixed"]) < 2 * n.U / 3


def test_electric_replay(monkeypatch):
    d = json.loads(n.OUT.read_bytes())
    t, c, A, _, sites, _ = n.m.src.chart(1, False)
    idx = [t.seams.index(uv) for uv in sites]
    monkeypatch.setattr(
        n.history, "WAITS", [row["selected"]["age"] for row in d["refined"]]
    )
    raw = n.history.history(c.toarray(), A * 6, idx)
    for row in d["refined"]:
        i, j, k = row["positions"]
        reading = row["selected"]
        signs = []
        for a, b in [(i, j), (j, i)]:
            cond = []
            for y in (0, 1):
                total = 0
                for z in (0, 1):
                    choices = {b: y, k: z}
                    h = sum(choices[v] << r for r, v in enumerate(sorted(choices)))
                    u = np.exp(raw[a, reading["age"], h])
                    total += (-u.imag if a == i else u.real) / 2
                cond.append(total)
            signs.append(cond)
        for order, reports in enumerate(reading["reports"]):
            first, second = signs[:: 1 - 2 * order]
            x, y = first
            c0, c1 = second
            expected = (
                np.array(
                    [[1 + x, 1 + y, 1 - x, 1 - y], [1 + c0, 1 - c0, 1 + c1, 1 - c1]]
                )
                / 4
            )
            np.testing.assert_allclose(
                expected, np.array(reports["products"]) / n.U, rtol=0, atol=2e-8
            )
            assert (
                abs(((x - y) / 2 + min(c0, -c1)) / 2 - reports["observed"] / n.U) < 2e-8
            )


def test_exact_counts_and_rounded_replay():
    from pytest import raises

    d = {"age": 100, "bound": 8500000000, "products": [19, 20]}
    n.check({**d, "products": [20, 21]}, d, n.TOL)
    for field, value in (("age", 101), ("bound", 8500000001), ("products", [19, 41])):
        with raises(AssertionError):
            n.check({**d, field: value}, d, n.TOL)
