"""Checks for the held response, archive and depth diagnostic."""

import json
from pathlib import Path
import numpy as np
import pytest
from . import witness_reader as reader, receipt_check, depth_reader

ROOT = Path(__file__).parent


def test_actual_routes():
    assert receipt_check.audit() == json.loads((ROOT / "receipts.json").read_text())


def test_held_and_muted():
    result = reader.run()
    assert result["hashes"] == json.loads((ROOT / "witness.json").read_text())["hashes"]
    v = result["verification"]
    assert v["true_links"] == v["found"] == 30 and v["false"] == 0
    test = result["observations"]
    on = test["held"]
    off = test["phase_disabled"]
    assert on["prediction_rms"] < on["null_rms"] < on["shuffled_rms"]
    assert off["prediction_rms"] > off["null_rms"]
    assert on["residual_matrix_norm"] < off["residual_matrix_norm"] / 3
    assert abs(test["shuffled"]["linear"]["mean"][1]) < 0.03


def test_sealed_schema_and_tamper(tmp_path):
    with np.load(reader.FOLDER / "off.npz") as data:
        packet = dict(data)
    file = tmp_path / "copy.npz"
    np.savez(file, **packet, forecast=np.zeros(2))
    with pytest.raises(ValueError, match="unexpected input"):
        reader.load(file)
    packet["stamp_late"][0] += 1
    np.savez(file, **packet)
    with pytest.raises(ValueError, match="clock"):
        reader.load(file)


def test_depth_and_positive_control():
    audit = depth_reader.run()
    assert audit["positive_control"]["diag_gain_squared"] == pytest.approx(4.0)
    assert audit["translation"]["all_gain_unrestricted"] < 0
    assert audit["translation"]["diag_gain_squared"] == 0
