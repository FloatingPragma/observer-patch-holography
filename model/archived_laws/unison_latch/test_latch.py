"""Hold the entrance and detector banks fixed across both ablations."""

import json
import numpy as np
import pytest
from . import acquire as A, forecast as F, score, law


def test_archive_and_ablations():
    bank, p = F.forecast()
    np.testing.assert_allclose(bank, A.banks(), atol=2e-12, rtol=0)
    assert p["meter"]["debit"] == pytest.approx(1 / 12)
    result = score.score()
    expected = json.loads((A.HERE / "score.json").read_text())
    assert (
        result["receipt"] == expected["receipt"]
        and result["forecast"] == expected["forecast"]
    )
    assert result["arms"] == expected["arms"]
    assert len(result["disjoint"]) == 8
    for tag, arm in result["arms"].items():
        lo, hi = arm["chsh"]
        assert lo <= p["arms"][tag]["chsh"] <= hi
        for key, obs in arm["settings"].items():
            for field, (a, b) in obs["bands"].items():
                assert obs["hits"][field]
                assert a - 1e-10 <= p["arms"][tag]["settings"][key][field] <= b + 1e-10
        assert result["ordinary"][tag]["strict"] == 66
        assert result["ordinary"][tag] == pytest.approx(
            expected["ordinary"][tag], rel=1e-9, abs=1e-8
        )
    assert result["arms"][law.LAW]["chsh"][0] > 2
    assert result["arms"][law.TAGS["separate"]]["chsh"][1] < 2
    fresh = result["fresh"]
    assert fresh["counts"] == expected["fresh"]["counts"]
    assert fresh["n"] == 512 and fresh["wins"] == 447
    assert fresh["local_tail"] < 1e-8
    assert abs(fresh["chsh"] - 2 * np.sqrt(2)) < 3 * fresh["se"]


@pytest.mark.parametrize("ctrl", list(law.TAGS))
def test_multistep_replay(ctrl):
    run = law.simulate(0, A.SEED + 2, control=ctrl)
    law.audit(*run)
    i, t, h, _ = law.deliver(*run, 3)
    assert i["passes"] > 1 and score.follow((i, t, h)) == 2
    corrupt = h.copy()
    corrupt[:] = 0
    with pytest.raises(ValueError, match="pair survived"):
        score.follow((i, t, corrupt))


def test_threshold_guard():
    with pytest.raises(ValueError, match="branch unavailable"):
        A.branch("plus", [-1, 1])
    with pytest.raises(ValueError, match="unknown control"):
        law.simulate(0, A.SEED, control="unknown")
