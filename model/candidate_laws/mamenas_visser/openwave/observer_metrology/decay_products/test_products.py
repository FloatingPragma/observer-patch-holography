from copy import deepcopy
import json

import numpy as np
import pytest

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.charged_leptons import __main__ as source
from .__main__ import completions, inspect_row


def test_individual_products_differ_at_identical_total_records():
    rows = completions(0.04018994317)
    for particles in rows.values():
        a = np.asarray(particles)
        np.testing.assert_allclose(a[:, [0, 1, 3]].sum(0), [0.04018994317, 0, 0], atol=1e-16)
        np.testing.assert_allclose(a[:, 0]**2, a[:, 1]**2 + a[:, 2]**2, atol=1e-18)
    assert len(rows["one_heavy_neutral"]) != len(rows["two_massless_neutrals"])
    assert rows["charged_conjugate_pair"][0][3] != 0


def test_join_rejects_marginals_without_same_source_support():
    d = json.loads((source.HERE / "results.json").read_text())
    rows = d["readings"]["L13"]["stations"][0]["arms"]["passive_matched"]["192"]["terminal_records"]
    row = next(r for r in rows if r["start_tag_mode"] == [2, 0])
    result = inspect_row(row, parent=2, daughter=1, mode=259, starts=d["shots_per_input"])
    assert result["inclusive_emission"] == 212738
    assert result["refused_after_emission"] == 28
    wrong = deepcopy(row)
    wrong["mode_counts_including_refusals"][258] += 1
    wrong["mode_counts_including_refusals"][259] -= 1
    with pytest.raises(ValueError, match="support"):
        inspect_row(wrong, parent=2, daughter=1, mode=259, starts=d["shots_per_input"])
    wrong = deepcopy(row)
    joint = wrong["accepted_refused__tag__no_soft_resolved__Yplus_minus"]
    joint[0][1][2][0] -= 1
    joint[0][2][2][0] += 1
    with pytest.raises(ValueError, match="support"):
        inspect_row(wrong, parent=2, daughter=1, mode=259, starts=d["shots_per_input"])
