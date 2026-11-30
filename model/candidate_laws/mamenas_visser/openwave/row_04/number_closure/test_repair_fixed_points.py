import json

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_04.number_closure import repair_fixed_points as experiment


def test_original_repair_source_and_all_contacts():
    receipt = experiment.run()
    assert receipt == json.loads((experiment.HERE / "repair_fixed_points.json").read_bytes())
    assert receipt["word_census_by_disagreeing_edges"]["5"] == 24
    assert receipt["checked_seam_and_stock_settings"] == 240


@pytest.mark.parametrize("reads", [(1, 2/3), (.75, 5/9), (1, float("nan"))])
def test_marginals_and_wrong_joint_returns_are_insufficient(reads):
    with pytest.raises(AssertionError):
        experiment.certify(reads)
