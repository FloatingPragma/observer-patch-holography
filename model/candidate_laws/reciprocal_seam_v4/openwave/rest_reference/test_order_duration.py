"""Compare the two receipts with native visits and reversed priority."""

import json
from pathlib import Path

import numpy as np

from . import order_duration as study
from ...runner import check
from ..consensus import lapse

DATA = json.loads(Path(study.__file__).with_suffix(".json").read_bytes())


def test_receipts():
    check(study.read(), DATA)
    assert DATA["manifest_sha256"] == (
        "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    for field in (0, -1):
        rows = [r for r in DATA["panels"].values() if r["gate_reference"] == field]
        assert len(rows) == 6 and sum(r["issuers"] for r in rows) == 164592
        for row in rows:
            assert row["radius"] < 0.0000121
            assert row["charge_to_duration_radius"] < 0.00175
            assert row["even"] + row["radius"] < 0.762
            assert row["odd"] - row["radius"] > 0.912
            assert row["contrast_lower"] > 0.22044


def test_visits_and_priority():
    path = lapse.ROOT
    source = json.loads((path / "slice202/long_13952.json").read_bytes())
    order = json.loads((path / "rest_reference/neutral_order.json").read_bytes())
    bank = json.loads((path / "consensus/lapse.json").read_bytes())
    durations = {}
    for key, t in source["panels"].items():
        row = DATA["panels"][key]
        charge = order["panels"][key]
        s, i = lapse.launch_floor.setup(t)
        assert i == row["mirror"]
        left, right = s.launch(), np.eye(6)[i]
        inputs = dict(
            even=(left + right) / np.sqrt(2),
            odd=(left - right) / np.sqrt(2),
            sharp=left,
            phase_pi_over_three=(left + np.exp(1j * np.pi / 3) * right) / np.sqrt(2),
        )
        p, _, d = lapse.filtered(s, bank["panels"][key]["weights"])
        durations[key] = p
        for tag, v in inputs.items():
            assert abs(v.conj() @ p @ v - row[tag]) < row["radius"]
        # Initial two-visit duration contrast from the first neutral meeting.
        meeting = 1 if charge["count"] == 4 else 1 - charge["earlier"][1][0]
        e, o = inputs["even"], inputs["odd"]
        assert abs(o @ d @ o - e @ d @ e - lapse.RATE * meeting) < 1e-12
    for a, b in ((0, 10), (1, 11), (2, 4), (3, 5)):
        x, y = f"panel_{a:02d}", f"panel_{b:02d}"
        sx, sy = [lapse.launch_floor.setup(source["panels"][k])[0] for k in (x, y)]
        align = [sy.words.index(w) for w in sx.words]
        assert (
            np.max(abs(durations[x] - durations[y].conj()[np.ix_(align, align)]))
            < 1e-11
        )
    a, b = [order["panels"][k] for k in ("panel_00", "panel_10")]
    assert a["sharp_minus_even"] > 0.044 and b["sharp_minus_even"] < -0.044
