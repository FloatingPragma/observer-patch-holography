"""Rebuild the candidate assessment and test that the evidence checks discriminate."""

from model.candidate_laws.duet import evaluate_law as evaluation
from model.candidate_laws.duet.receipts import same


def test_scorecard_and_observer_records():
    result = evaluation.evaluate()
    assert result["candidate"] == "duet"
    for path, content in evaluation.outputs(result).items():
        assert path.read_text(encoding="utf-8") == content


def test_receipt_roundoff_does_not_hide_different_readings():
    recorded = {"counts": [17, 31], "p": 0.125}
    assert same({"counts": [17, 31], "p": 0.125000000001}, recorded)
    assert not same({"counts": [16, 32], "p": 0.125}, recorded)
    assert not same({"counts": [17, 31], "p": 0.126}, recorded)
    assert not same({"counts": [17, 31], "p": float("nan")}, recorded)
    assert not same({"counts": [17, 31]}, recorded)
