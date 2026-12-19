"""Check the observer translation, clock budget, withheld flux and echo integrals."""

import json
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm

from .. import records
from . import one, views, read


def test_translation_and_views():
    first = one.run()
    second = one.run(home=79)
    assert first["seal"]["active_sha256"] == second["seal"]["active_sha256"]
    a, b = first["reading"], second["reading"]
    for tag in ("work", "aperture", "z"):
        for k, v in a[tag].items():
            np.testing.assert_allclose(v, b[tag][k], atol=1e-11)
    shift = np.vstack(
        [np.subtract(a["positions"][s], b["positions"][s]) for s in ("plus", "minus")]
    )
    assert np.linalg.norm(shift[0]) > 0
    assert np.max(abs(shift - shift[0])) < 1e-13
    chart = views.run()
    saved = json.loads((read.HERE / "views.json").read_bytes())
    assert saved["seal"] == chart["seal"] == first["seal"]
    assert chart["common_flux"]["dof"] == 113 * 79
    np.testing.assert_allclose(chart["common_flux"]["tail"], a["residual_tail"])
    for row, old in zip(chart["views"], saved["views"], strict=True):
        for k, x in row.items():
            np.testing.assert_allclose(x, old[k], atol=1e-20, rtol=1e-10)
        assert row["peak_bound"] < 1 and row["sign_tv_bound"] < 0.044
        change = row["change"]
        for start, duration in zip((16, 126), row["hypothetical_echo"], strict=True):
            assert duration > 0 and start + duration < 127
            length = quad(
                lambda t: 1 / (1 + change * (t - 15) / 112), start, start + duration
            )[0]
            np.testing.assert_allclose(
                length, 2 * row["far_comoving"], atol=1e-13, rtol=0
            )
        if change == 0:
            np.testing.assert_allclose(row["sign_tv_bound"], a["tracks"]["hand_bound"])
            assert row["coupling_times_flux_unit_squared_ceiling"] == 0
        else:
            assert row["coupling_times_flux_unit_squared_ceiling"] > 0


def test_joint_scan():
    d = json.loads((read.HERE / "distance.json").read_bytes())
    o = json.loads((read.HERE / "overlap.json").read_bytes())
    assert records.booking.digest(read.HERE / "distance.json") == o["input"]
    assert o["slots"] == 8 * sum(len(v) for v in d["cases"].values())
    assert o["slots"] * 2 * norm.sf(5) < 0.01
    turns = {
        (k, r["i"], r["j"])
        for k, rows in d["cases"].items()
        for r in rows
        if "turn" in r["classes"]
    }
    assert turns == {(r["key"], r["i"], r["j"]) for r in o["cases"]}
    same = next(
        r for r in o["cases"] if (r["key"], r["i"], r["j"]) == (one.KEY, 15, 127)
    )
    saved = json.loads((read.HERE / "one.json").read_bytes())["reading"]
    for k, v in same["z"].items():
        np.testing.assert_allclose(v, saved["z"][k])
    assert same["clear"] and all(x > 5 for x in same["z"].values())
