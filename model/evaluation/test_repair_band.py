"""The cell Gram frame must be carried by the actual registered operator."""
import json
from pathlib import Path

import numpy as np
import pytest

from model.executable_model import cell, laws
from . import repair_band


def test_archive_covers_every_registered_generator_response():
    measured = repair_band.run()
    saved = json.loads(Path(repair_band.__file__).with_suffix(".json").read_text())
    generator_laws = {name for name in laws.names() if hasattr(laws.load(name), "generator")}
    assert set(measured) == set(saved) == generator_laws
    for name, row in measured.items():
        archived = saved[name].copy()
        errors = archived.pop("frobenius_errors")
        assert archived == {key: value for key, value in row.items() if key != "frobenius_errors"}
        assert row["lifted_rank"] == 3
        assert row["frobenius_errors"] == pytest.approx(errors, rel=0, abs=1e-12)


def test_wrong_slow_projector_fails_even_with_the_same_spectrum(monkeypatch):
    candidate = laws.load("null_hopping")
    kinetic = cell().laplacian().toarray()/2
    perm = [1, 0, *range(2, 12)]
    other = kinetic[np.ix_(perm, perm)]
    np.testing.assert_allclose(np.linalg.eigvalsh(other), np.linalg.eigvalsh(kinetic), atol=1e-14)
    monkeypatch.setattr(candidate, "generator", lambda _: other)
    monkeypatch.setattr(candidate, "response", lambda _: other)
    with pytest.raises(ArithmeticError, match="incompatible generator or Gram frame"):
        repair_band.measure(candidate)
    monkeypatch.setattr(candidate, "response", lambda _: kinetic)
    with pytest.raises(ArithmeticError, match="declared response differs"):
        repair_band.measure(candidate)


def test_known_coupling_gram_does_not_fix_scalar_squared_energies(monkeypatch):
    candidate = laws.load("scalar_channel")
    board = cell()
    original = candidate.generator(board)
    response = candidate.response(board)
    seams = [i for i, (kind, _) in enumerate(candidate.basis(board)) if kind == "seam"]
    changed = original.copy()
    # This extra rotationally covariant term leaves the seam–wedge coupling
    # and its Gram untouched, but D² no longer preserves seam states.
    changed[np.ix_(seams, seams)] += .1 * response
    monkeypatch.setattr(candidate, "generator", lambda _: changed)
    with pytest.raises(ArithmeticError, match="incompatible generator or Gram frame"):
        repair_band.measure(candidate)
