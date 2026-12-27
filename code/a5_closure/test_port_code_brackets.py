"""The twelve port answers close under brackets and turn among themselves under the sixty rotations."""

from __future__ import annotations

import importlib.util
from pathlib import Path


def _load():
    path = Path(__file__).with_name("port_code_brackets.py")
    spec = importlib.util.spec_from_file_location("port_code_brackets", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_brackets_and_turns_of_the_code():
    summary = _load().main()
    assert summary["brackets_checked"] == 66
    assert summary["bracket_coefficient_rank"] == 11
    assert summary["trace_spectrum"] == {"10": 1, "2": 6, "2/5": 5}
    assert summary["rotations_generated"] == 60
    assert summary["transitive_on_ports"] is True
