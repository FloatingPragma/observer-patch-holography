"""Preserve original counts when challenging repeatability and field leakage."""

import gzip
import json
from pathlib import Path

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_06.transverse_doublet.headline import (
    check,
)


HERE = Path(__file__).resolve().parent


def records():
    return json.loads((HERE / "results.json").read_bytes()), json.loads(
        gzip.decompress((HERE / "counts.json.gz").read_bytes())
    )


def test_nonrepeatable_station_record():
    data, counts = records()
    bank = counts[str(data["seeds"][0])]["charged_exterior"]["angular"][
        "sixty/material"
    ]["hub_plus_axial"]
    bank[0][0][0] -= 1
    bank[0][1][0] += 1
    with pytest.raises(AssertionError):
        check(data, counts)


def test_hidden_axial_clicks_on_one_calibrator():
    data, counts = records()
    banks = counts[str(data["seeds"][0])]["L13_port4"]["calibrators"]["x"]
    for idle, active in banks:
        active[0] += active[1]
        active[1] = 0
    with pytest.raises(AssertionError):
        check(data, counts)
