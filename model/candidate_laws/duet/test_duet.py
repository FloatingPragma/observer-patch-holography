"""Rebuild the candidate assessment and test that the evidence checks discriminate."""

import numpy as np

from model.candidate_laws.duet import candidate
from model.candidate_laws.duet import evaluate_law as evaluation
from model.candidate_laws.duet.geometry import face_means
from model.candidate_laws.duet.geometry.source import F
from model.candidate_laws.duet.openwave import phase_limit, reunion, ring_gate
from model.candidate_laws.duet.receipts import same


def test_scorecard_and_observer_records():
    result = evaluation.evaluate()
    assert result["candidate"] == "duet"
    assert all(r["evidence"] for group in result["requirements"] for r in group["criteria"])
    for path, content in evaluation.outputs(result).items():
        assert path.read_text(encoding="utf-8") == content


def test_receipt_roundoff_does_not_hide_different_readings():
    recorded = {"counts": [17, 31], "p": 0.125}
    assert same({"counts": [17, 31], "p": 0.125000000001}, recorded)
    assert not same({"counts": [16, 32], "p": 0.125}, recorded)
    assert not same({"counts": [17, 31], "p": 0.126}, recorded)
    assert not same({"counts": [17, 31], "p": float("nan")}, recorded)
    assert not same({"counts": [17, 31]}, recorded)


def test_uniform_holder_clock_limit():
    limits = phase_limit.verify()
    assert limits["ticks_for_one_in_a_thousand"] == 5407


def test_reciprocal_clock_controls():
    report = reunion.verify()
    assert report["runs"]["T"]["violations"]["both"]["worst"] == "14/11"
    assert report["doublet_low_reserve"]["ticks"]["longer_carried"] > 0.4


def test_motion_after_a_closed_circuit():
    result = ring_gate.verify()
    low, high = (panel["responses"] for panel in result["comparisons"])
    assert "moved" not in low["1_to_8"] and "moved" not in low["-1_to_9"]
    assert low["-1_to_8"]["moved"] > 0.16 and low["1_to_9"]["moved"] > 0.16
    assert all(row["moved"] > 0.16 for row in high.values())


def test_joint_clock_readings_at_fixed_individual_rates():
    result = face_means.verify()
    assert result["fixed_means"]["all"]["individual_diagonals_rank"] == 5


def test_face_work_can_change_without_a_ball_crossing():
    """A face and its five diagonal pairs give different regional inventories."""
    law = candidate.ExponentialRepair(np.ones(20, int), *candidate.graph())
    law.reserve2[:] = 6
    law.reserve2[[0, 10]] = 7
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    on_face = []
    for i, j in [(10, 15), (15, 6)]:
        before = law.reserve2[list(F)].sum()
        address = law.mesh.pair.tolist().index(sorted((i, j)))
        op = candidate.Opportunity("reserve", address, int(i > j))
        row, _ = law.compare(op, recorded_choices=[{"answer": "ready"}] * 2)
        assert row["outcome"] == "transferred"
        assert law.reserve2[list(F)].sum() - before == int(j in F) - int(i in F)
        assert set(np.flatnonzero(law.reserve2 == 7)) == {0, j}
        on_face.append(int(law.reserve2[list(F)].sum() - 30))
    assert on_face == [0, 0]
