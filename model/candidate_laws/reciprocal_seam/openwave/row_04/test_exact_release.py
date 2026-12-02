"""A symmetric weak pair has identical sharp loads and a different X readout."""

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_04 import exact_release


def test_source_supports_the_release_theorem():
    exact_release.verify()


def test_phase_change_survives_gram_check_but_fails_singlet_check(monkeypatch):
    write = exact_release.charged_write

    def symmetric_write(left, right):
        column = write(left, right)
        if {left, right} == {exact_release.VACANT, exact_release.DOUBLE}:
            return {label: abs(amplitude) for label, amplitude in column.items()}
        return column

    monkeypatch.setattr(exact_release, "charged_write", symmetric_write)
    with pytest.raises(ValueError, match="Strict write differs from the singlet columns"):
        exact_release.verify()


def test_false_strict_collar_on_two_singles_is_rejected(monkeypatch):
    write = exact_release.charged_write

    def false_contrast(left, right):
        column = write(left, right)
        if left == right == exact_release.WEAK_UP:
            return {(coin, 2, x, y): value for (coin, _, x, y), value in column.items()}
        return column

    monkeypatch.setattr(exact_release, "charged_write", false_contrast)
    with pytest.raises(ValueError, match="written collar disagrees"):
        exact_release.verify()
