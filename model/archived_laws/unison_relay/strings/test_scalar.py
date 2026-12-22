"""Check the dual scalar from intact controls and a broken-loop contrast."""

import json
from math import pi
import numpy as np
from ..echo.test_echo import compare
from . import runs, scalar


def test_held_and_unconditioned():
    r = scalar.report()
    compare(r, json.loads((runs.HERE / "scalar.json").read_bytes()))
    for name, n, hits, local in (("initial", 79, 66, 57), ("repeat", 89, 70, 53)):
        assert r[name]["global"]["used"] == n and r[name]["global"]["positive"] == hits
        assert r[name]["local"]["used"] == n and r[name]["local"]["positive"] == local
        assert r[name]["global"]["tail"] < 0.01
    assert r["initial"]["local"]["tail"] < 0.01 < r["repeat"]["local"]["tail"]
    controls = r["controlled"]
    for row in controls["rows"]:
        assert max(row[k] for k in ("closure", "forward", "error")) < 1e-10
        assert row["branch_margin"] > 1e-3
        assert not any(row["winding"][0])
    assert sum(len(x["agrees"]) for x in controls["rows"]) == 29
    for c in controls["route_controls"]:
        assert c["difference"][0] < 1e-10 and c["difference"][1] > 1
    assert all(
        v["n"] == 16 and v["log_vs_swapped"] > 200 for v in controls["fresh"].values()
    )


def test_integer_change_and_fractional_control():
    _, (i, t, h) = next(runs.load())
    d, b, orient = scalar.layout(i)
    # Diagnostic corruptions, never counted as settlements.
    phi = np.linspace(-4.0, 3.3, 12)
    current = np.arange(30) % 3 - 1
    e = (current + b @ phi)[None, :]
    psi, err = scalar.recover(b, e)
    assert err < 1e-12
    np.testing.assert_allclose(psi[0], np.exp(2j * pi * (phi - phi[0])), atol=1e-11)
    assert scalar.recover(b, e + current)[1] < 1e-12
    for edge in range(30):
        bad = e.copy()
        bad[0, edge] += 0.25
        assert scalar.recover(b, bad)[1] > 1.0
    assert np.linalg.norm(d @ current) > 0
