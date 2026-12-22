"""Retally the released pages, including comparisons the data do not resolve."""

import gzip
from hashlib import sha256
import json
from math import log

import numpy as np
import pytest

from . import flight, rim_report, rim_score


@pytest.fixture(scope="module")
def pages():
    raw = gzip.decompress(rim_report.PAGES.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "f663d04802e5e69fc2aec6d44a6c52ce37de654d509f0bfb0047883c8e13073b"
    )
    return raw


def test_separate_launches(tmp_path, pages):
    reports, free = rim_report.unpack(pages)
    assert (
        reports["deeper"]["manifest"]
        == "fac2e45e6f36a3ca9c503f67db354ad20ddc72fd34b84aa213bc65f82b37ccfa"
    )
    assert (
        free["manifest"]
        == "064acb6e7396065aacdf50ea5ed902410666cbb6d12faf6f3da43cddebcfdc98"
    )
    root = tmp_path / "rerun"
    rim_report.prepare(root, pages)
    assert sorted(p.name for p in root.iterdir()) == [
        "FREE.md",
        "PLAN.md",
        "outer.json",
    ]
    assert (
        sha256((root / "outer.json").read_bytes()).hexdigest()
        == "de49e2b487b60f623e0b82997284f699804c65505e86da7a748c7037b2ce4411"
    )
    assert set(rim_score.records(root, True)) == {"face", "ring"}
    with pytest.raises(FileExistsError):
        rim_report.prepare(root, pages)


def test_wrong_report(pages):
    panel = json.loads(pages)
    panel[-1]["manifest"] = "0" * 64
    rim_report.compare(pages, flight.encode(panel))
    row = panel[-1]["records"][0]
    row[2] = (row[2] + 1) % 20
    with pytest.raises(ValueError, match="Different free"):
        rim_report.compare(pages, flight.encode(panel))
    row[2] = True
    with pytest.raises(ValueError, match="Invalid home"):
        rim_report.unpack(flight.encode(panel))
    row[2] = 15
    row[1].reverse()
    with pytest.raises(ValueError, match="Unbooked"):
        rim_report.unpack(flight.encode(panel))
    row[1].reverse()
    panel[2]["records"][0][-1][0] += 1
    with pytest.raises(ValueError, match="Different deeper"):
        rim_report.compare(pages, flight.encode(panel))
    panel[2]["records"][0][-1][0] = -1
    with pytest.raises(AssertionError):
        rim_report.unpack(flight.encode(panel))


def test_clock_and_receiver_predictions(pages):
    results = rim_report.reproduce(pages)
    for law, marks in (("duet", [90538, 34502]), ("duet_shared", [76776, 29411])):
        native = results["free"][law]
        assert native["marks"] == marks
        assert native["mean"] + native["radius"] < 0.636
        assert native["log_e"] < log(80) < native["log_equal"]
        angles = results["angles"]
        assert angles[law + "/1"]["ball"] > log(40)
        assert angles[law + "/2"]["log_four"] < log(40)
    assert len(results["transfer"]) == 3
    for key, counts in results["transfer"].items():
        assert counts["max_diff"] < 0.014 < counts["radius"] < counts["max_control"]
        assert sum(counts["actual"]) == pytest.approx(1)
        a = results["angles"][key]
        for model in ("graph", "raw", "centred"):
            missed = np.abs(np.subtract(a["mean"], a[model])) > a["radius"]
            assert missed.tolist() == [
                model != "graph",
                model != "graph" and (model, key) != ("centred", "duet/3"),
            ]
        contrast = a["contrast"]
        assert (contrast["diff"] < -contrast["radius"]) == (key != "duet/3")
        assert contrast["log_e"] > log(60)
    panels = results["clocks"]["panels"]
    assert len(panels) == 5
    for panel in panels.values():
        assert panel["p"] > 0.01
        for kind in ("load", "face"):
            error = np.subtract(panel[kind]["mean"][1:], panel["prediction"])
            assert (np.abs(error) < panel["radius"]).all()
