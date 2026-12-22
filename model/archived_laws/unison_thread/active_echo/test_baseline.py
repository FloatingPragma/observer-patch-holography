"""The even timing reversal survives changes of neither route nor baseline."""

from pathlib import Path
import json

from . import baseline, guard, read, source

HERE = Path(__file__).parent


def test_report_identity():
    for file, module in (("results", read), ("guard", guard), ("source", source)):
        assert module.report() == json.loads((HERE / (file + ".json")).read_bytes())


def test_subject_and_blank():
    d = baseline.paired()
    assert d == json.loads((HERE / "baseline.json").read_bytes())
    assert d["matched_calibrations"] == 192
    assert d["equal_first"]["elapsed"] == dict(
        decreases=4, ties=71, increases=5, mean=0
    )
    assert d["equal_first"]["divergent"] == 12
    rows = d["rows"]
    assert len(rows) == 40
    assert sum(r["signed"][1] - r["signed"][0] for r in rows) == -28
    assert sum(r["blank"][0] - r["blank"][1] for r in rows) == 30
    assert sum(sum(r["signed"]) - 2 * r["blank"][0] for r in rows) == -30
    assert sum(sum(r["signed"]) - 2 * r["blank"][1] for r in rows) == 30
