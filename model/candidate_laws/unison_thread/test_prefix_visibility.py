"""After verifying the whole settlement, physically withhold future input."""

import json

import pytest

from . import reader, run, window


@pytest.mark.parametrize(
    "panel,key", [("phase", "L3-1503001"), ("confirm", "L3-1513001")]
)
def test_each_release_uses_only_its_prefix(panel, key):
    if panel == "confirm":
        info, tape, _ = window.read()
    else:
        info, tape, _, _ = run.receive(key, 0, run.HERE / panel)
    result = json.loads((run.HERE / (panel + ".json")).read_bytes())
    batch = result["history"] if panel == "confirm" else result["cases"][key]
    for t in range(1, min(22, info["passes"]) + 1):
        through, visible = window.through(info, tape, t)
        actual = reader.forecasts(through, visible)
        expected = [
            {k: v for k, v in row.items() if k not in ("sign", "fair")}
            for row in batch["releases"]
            if row["t"] <= t
        ]
        assert actual == expected
