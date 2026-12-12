"""Check positive readings, distinguishable changes and genuine blind directions."""
from pathlib import Path
import json
import subprocess
import sys

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_01.remote_charge import recover


@pytest.fixture(scope="module")
def detector():
    data = recover.pinned(recover.WINDOW, recover.INPUT)
    _, _, selected, matrix = recover.operators(
        [row[:6] for row in data["field_edges"]], data["field_faces"], data["field_receivers"])
    return selected, matrix


def test_real_launch_and_time_order(detector):
    selected, matrix = detector
    assert selected == [4, 5, 8, 16]
    assert matrix[selected, :].det() == 6
    pulse = [sp.Rational(1, 5), -700, 0, sp.Rational(1, 100003)]
    synthetic = matrix * sp.Matrix(pulse)
    assert recover.decode(matrix, selected, synthetic) == pulse
    synthetic[25] += 1
    with pytest.raises(ValueError, match="unused reading"):
        recover.decode(matrix, selected, synthetic)


def test_offsets_and_equal_split():
    assert recover.two_labels({-3, 0}) == {"parent": "-3", "one_whole": True}
    assert recover.two_labels({-5, 0}) == {"parent": "-5", "one_whole": True}
    assert recover.two_labels({-1, 1}) == {"parent": "0", "one_whole": False}
    assert recover.two_labels([-1, -1]) is None
    with pytest.raises(ValueError, match="more than two"):
        recover.two_labels([-3, -2, 0])


def test_registered_replay_and_mutation():
    stored = json.loads((recover.HERE / "readings.json").read_bytes())
    native = stored["collider"]
    assert recover.assay(native) == stored["result"]
    assert native["traces"]["gradient"] == native["traces"]["hidden"] == native["traces"]["original"]
    native["traces"]["halves"] = native["traces"]["original"]
    with pytest.raises(ValueError, match="halves"):
        recover.assay(native)


def test_failed_gate_exits_and_preserves_file(tmp_path):
    # A validly encoded but incorrect stored Collider trace fails the same CLI gate.
    original = (recover.HERE / "readings.json").read_bytes()
    stored = json.loads(original)
    stored["collider"]["traces"]["offset"] = stored["collider"]["traces"]["halves"]
    path = tmp_path / "readings.json"
    path.write_text(json.dumps(stored))
    before = path.read_bytes()
    code = f"""
from model.candidate_laws.reciprocal_seam.openwave.row_01.remote_charge import recover
recover.HERE = recover.Path({str(tmp_path)!r})
recover.main()
"""
    proc = subprocess.run([sys.executable, "-B", "-c", code], cwd=Path(__file__).resolve().parents[6],
                          text=True, capture_output=True)
    assert proc.returncode and "ValueError: offset" in proc.stderr
    assert path.read_bytes() == before
