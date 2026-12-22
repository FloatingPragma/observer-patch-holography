"""Regression checks for the two scientific vetoes in the standalone release check."""
import json
import subprocess
import sys
from pathlib import Path

import pytest


HERE = Path(__file__).resolve().parent
RECEIPT = Path("model/candidate_laws/mamenas_visser/openwave/row_04/independent_release/records.json")


@pytest.mark.parametrize(("alteration", "message"), [
    ("displaced", "held address mismatch"),
    ("bell_loss", "native Bell target lost"),
])
def test_modified_measurement_is_rejected(tmp_path, alteration, message):
    record = next(parent / RECEIPT for parent in HERE.parents if (parent / RECEIPT).exists())
    banks = json.loads(record.read_text())
    if alteration == "displaced":
        lot = banks["labs"][0]["flights"][0]
        counts = lot["panels"][-1]["readers"]["native"]["swap_plus"]
        source = lot["unsealed_source_edge"][0]
        other = (source + 1) % len(counts)
        counts[source], counts[other] = counts[other], counts[source]
    else:
        bins = banks["labs"][0]["calibration"]["settings"][0]["draws"]
        bins[0][0] -= 1
        bins[0][1] += 1
    modified = tmp_path / "modified.json"
    modified.write_text(json.dumps(banks))
    run = subprocess.run([sys.executable, "-B", str(HERE / "headline.py"), "--receipt", str(modified)],
                         text=True, capture_output=True)
    assert run.returncode != 0
    assert message in run.stderr
