"""A separate spectator calculation and checks of the complete two-episode law."""

import json

import numpy as np
import pytest

from . import pulse_return as p


def spectator():
    # Independent single-2 basis, with slot zero for its absence. Replace the
    # original home by a blank, then use the known outward hit to move R into H.
    n = p.N
    eye = np.eye(n, dtype=complex)
    h, r = p.HOME, p.RELAY

    def turn(i, j, full=False):
        perm = eye.copy()
        perm[[i + 1, j + 1]] = perm[[j + 1, i + 1]]
        return perm if full else (eye + 1j * perm) / (1 + 1j)

    before = eye
    for parity, replace in ((0, h), (1, r)):
        for i in range(parity, n - 2, 2):
            if i != replace or parity == 0:
                before = turn(i, i + 1, full=i == replace) @ before
    left = turn(h, r + 1) @ before
    right = turn(r + 1, r + 2) @ before
    z = left.conj().T @ right
    z[:, h + 1] = 0
    z[h + 1, :] = 0
    z[h + 1, h + 1] = z[0, 0]
    return z


def test_echo_and_phase_reversal_as_operator_identities():
    eye = np.eye(p.N)
    z = spectator()
    total = np.zeros((2, 2, p.N, p.N), complex)
    for a in (1j, -1j, 1):
        for b in (1j, -1j):
            one, both = p.effects(a, b)
            np.testing.assert_array_equal(one[0], eye / 16)
            np.testing.assert_array_equal(
                one[1], (eye - p.solo.d.hermitian(a * z)) / 32
            )
            np.testing.assert_array_equal(both[:, 0], one / 16)
            if a != 1:
                total += both / 4
    targets = np.outer([1 / 16, 1 / 32], [1 / 16, 1 / 32])
    np.testing.assert_array_equal(total, targets[:, :, None, None] * eye)
    plus, minus = [p.effects(a, a)[1] for a in (1j, -1j)]
    np.testing.assert_array_equal(plus[0, 1] - plus[1, 0], minus[1, 0] - minus[0, 1])
    np.testing.assert_array_equal(plus[:, :, 0, 0], targets)
    np.testing.assert_array_equal(minus[:, :, 0, 0], targets)


def test_second_sender_is_needed_only_after_clearing_the_tag():
    np.testing.assert_array_equal(p.missing_second(True), 0)
    assert p.missing_second(False)[0, 0] == 1 / 1024


def test_receipt_translation_and_back_action():
    saved = json.loads(p.OUT.read_text())
    for row, observed in zip(saved["trials"], p.report()["trials"], strict=True):
        shift = row["shift"]
        assert shift == observed["shift"]
        if shift is not None:
            k, g = p.solo.d.source(1 / 80, ((shift, 1),))
            assert row["energy"] == pytest.approx(p.solo.d.signs(k, g)[1], abs=1e-8)
        assert row["energy"] == pytest.approx(observed["energy"], abs=1e-10)
        assert row["uncleared_false_prompt"] == pytest.approx(
            observed["uncleared_false_prompt"], abs=1e-12
        )
        for label in ("positive_i", "negative_i", "untouched"):
            rec = row[label]
            for name, value in rec.items():
                np.testing.assert_allclose(
                    value, observed[label][name], rtol=0, atol=1e-12
                )
            table = np.array(rec["joint"])
            assert table.sum() + rec["failure"] == pytest.approx(1)
            np.testing.assert_allclose(
                table[:, 0], np.array(rec["first"]) / 16, atol=1e-13
            )
            assert np.all(table.sum(axis=1) <= rec["first"])
        if shift is not None:
            assert row["positive_i"]["skew"] > 8e-6
            assert row["negative_i"]["skew"] < -8e-6
    fixed = saved["trials"][1]["untouched"]
    assert fixed["second_fresh"][1] < fixed["first"][1] < 16 * fixed["joint"][0][1]
