"""Compare the two passive panels through the last observer report."""

import json

from . import trial


def test_passive():
    result = trial.passive()
    assert result == json.loads(trial.RECORD.read_text(encoding="utf-8"))["passive"]
    assert result["changed_entries"] > 0
    a, b = [result[k]["scores"] for k in ("A", "B")]
    assert a["at_20"] == b["at_20"]
    assert a["to_23"].index("1") == 2
    assert b["to_23"].index("1") == 1
