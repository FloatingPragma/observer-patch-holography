"""Replay the constructive process proof and two observer timing tests."""

import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).resolve().parent / "openRSI"


@pytest.mark.parametrize("reader", ["outgoing", "turn_scan"])
def test_clock_readings(reader):
    run_path(str(HERE / "thermal" / "shells" / (reader + ".py")), run_name="__main__")


def test_facet_process_blocks():
    run_path(str(HERE / "facets" / "check.py"), run_name="__main__")


def test_sparse_score_and_controls():
    module = run_path(str(HERE / "facets" / "construct.py"))
    example = json.loads((HERE / "facets" / "silent.json").read_text())
    example["coeff"][0][-1] = "-1/2"
    example["coeff"].append(example["coeff"][0])
    w = module["proposal"](example)
    assert w.S == 1 and w.S - w.loss_value() == Q(3, 65165)
    assert w.table(1, 1) == ((Q(1),),)
    assert w.dimensions == (7, 12, 7, 12)
    with pytest.raises(ValueError, match="bound"):
        module["proposal"]({**example, "bound": 0})
    with pytest.raises(ValueError, match="minimum zero"):
        module["make"]([[[[1]]]])
    with pytest.raises(ValueError, match="sums differ"):
        module["make"]([[[[1, 1], [0, 0]]]])
    with pytest.raises(ValueError, match="both minima"):
        module["make"]([[[[1, 0], [0, 0]]]])
