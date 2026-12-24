"""Check the unrestricted and discrete readings on all simultaneous source masks."""

import json
from pathlib import Path

from .survey_panel import collect


def test_all_seven_source_masks():
    data = collect()
    assert data == json.loads(Path(__file__).with_name("survey_panel.json").read_text())
    assert data["subsets"] == dict(fits=768, binary=768, right=768, forecast=4608)
    assert data["outside"] == dict(fits=36, binary=8, right=0, forecast=4)
    for row in data["readers"][:-1]:
        assert row["prefix"][-3:] == [6, 6, 7]
        assert row["subsets"][-4:] == [32, 128, 128, 128]
        assert row["lost_rank"] == [7] * 9 + [6]
        assert row["lost_subsets"] == [128] * 10
        assert row["hamming"] == 3
    assert data["readers"][-1]["prefix"][-1] == 2
