import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_20.far_field_audit import audit
from model.candidate_laws.mamenas_visser.openwave.row_20.return_leg_field.uniform_reference import (
    predict_from_timer,
)


@pytest.mark.parametrize(("cells", "source"), [(1, 0), (1, 3), (20, 0)])
def test_one_offer_matches_the_source_and_the_uniform_reference(cells, source):
    laplacian, transition, _, menu_size = audit.board_matrices(cells)
    potential, error, _ = predict_from_timer(laplacian, transition, source, 1)
    source_minus_blank = np.full(len(potential), -1.0 / len(potential))
    source_minus_blank[source] += 1
    np.testing.assert_allclose(potential, source_minus_blank / (2 * menu_size), atol=error, rtol=0)


def test_every_observed_radius_and_its_source_enrollment_are_retained():
    result = json.loads(Path(__file__).with_name("uniform_reference.json").read_bytes())
    domains = {(b["cells"], b["source"]): b for b in result["boards"]}
    assert set(domains) == {(1, 0), (1, 3), (20, 0), (80, 0), (320, 0)}
    for board in domains.values():
        shells = board["shells"]
        assert [shell["radius"] for shell in shells] == list(range(len(shells)))
        assert sum(shell["receivers"] for shell in shells) == board["ports"]
        assert shells[0]["receivers"] == 1
        for shell in shells:
            assert len(shell["readers"]) == 2
            for lab in shell["readers"]:
                for reader in ("clock", "sector"):
                    assert lab[reader]["contains_numerical_enclosure"]
