"""Regressions for the common-source signed history and the physical-turn controls."""
import gzip
import json

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_07.native_loop import headline as h


def data(name):
    body=(h.HERE/name).read_bytes()
    return json.loads(gzip.decompress(body) if name.endswith(".gz") else body)


def test_finite_loop_is_changed_by_the_read_path():
    minus=(-1,-1,-1)
    assert h.target("triangle",minus).real==pytest.approx(-1/8)
    assert h.target("fold",minus).real==pytest.approx(1/4)
    assert h.local_target("triangle",minus)==-1/32
    assert h.local_target("fold",minus)==3/16


def test_whole_cycle_counterfeit_preserves_each_bank_size():
    banks=data("counts.json.gz")
    row=banks["771137"]["cycle"]["triangle"]["sign_then_location_then_cyclic"][-1][0]
    row[0],row[1]=row[1],row[0]
    with pytest.raises(ValueError,match="triangle real"):
        h.replay(data("results.json"),banks)


def test_local_false_sign_preserves_original_starts():
    banks=data("local_counts.json.gz")
    row=banks["771157"]["triangle"]["sign_then_location_then_six"][-1][0]
    row[:]=[row[i^1] for i in range(64)]
    with pytest.raises(ValueError,match="six-sign"):
        h.replay_local(data("results.json"),banks)
