import gzip
import json
from pathlib import Path

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_04.orbital_line.headline import verify


def bank():
    return json.loads(gzip.decompress(Path(__file__).with_name("records.json.gz").read_bytes()))


def test_rejects_wrong_location_with_original_starts_preserved():
    data = bank()
    vote = data["labs"][0]["stops"]["150"]["arms"]["native"]["single_observer_verdict"]
    vote[0][0] -= 1
    vote[0][1] += 1
    with pytest.raises(AssertionError):
        verify(data)


def test_rejects_calibration_with_labels_visible_but_orbital_difference_missing():
    data = bank()
    data["spectra"][0]["analyzer"] = [1., 0., 0.]
    with pytest.raises(AssertionError):
        verify(data)
