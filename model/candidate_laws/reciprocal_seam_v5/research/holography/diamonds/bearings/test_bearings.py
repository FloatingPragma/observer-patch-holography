"""Check both ends, the angular obstruction and a matched control."""

import json
import os
from pathlib import Path

import pytest

from ...receivers import stream
from . import control, read


def test_registered_angles_and_delays():
    got = json.loads((read.HERE / "receipt.json").read_text())
    assert read.verify(got["archive"]) == got["check"]
    assert got["check"]["gap"] == 2
    got["archive"]["ports"][4].reverse()
    with pytest.raises(AssertionError):
        read.verify(got["archive"])


def test_control():
    report = control.control()
    assert report["windows"] == 28
    assert report["control_only"] == [[0, 6, 3729, 3728]]
    assert report["additional_ordered_pairs"] == 16737
    _, _, hist = stream.inputs()
    chains = [hist[stream.PANEL[j]]["productive_ticks"] for j in (0, 6)]
    assert (
        sum(i + 3728 <= t for n, t in (chains, chains[::-1]) for i in range(n + 1))
        == 16737
    )


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ, reason="requires full Level 202 arrays"
)
def test_archive():
    assert (
        read.extract(Path(os.environ["OPH_V5_OBSERVATIONS"]))
        == json.loads((read.HERE / "receipt.json").read_text())["archive"]
    )
