"""Tests of exact packet readings on the Hinge candidate."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import law, wave_readout as wave
from .screen import Screen


@pytest.mark.parametrize("level", range(6))
def test_two_repaired_links_interfere_in_one_received_word(level):
    screen = Screen(level)
    for phase in (1, -1):
        result = wave.compare(screen, phase)
        blank, left, right, pair = result["raw_at_two"]
        assert abs(left - blank) == abs(right - blank) == 6
        assert (left - blank) == phase * (right - blank)
        assert result["held"] == pair
        assert abs(pair - blank) == (12 if phase == 1 else 0)
        # Squaring each response before summing always predicts 72.
        assert (pair - blank) ** 2 != (left - blank) ** 2 + (right - blank) ** 2
        assert abs(result["listener_at_three"]) == 24
        assert result["first_nonmultiple_of_nine"] == (2 if phase == 1 else 3)
        changes = result["junction_at_one"]
        assert sorted(map(abs, changes)) == [0, 3, 3]
        assert abs(sum(changes)) == (6 if phase == 1 else 0)
        assert result["front_cells"] > 0
        assert result["shifted_mean_misses"] > 0


@pytest.mark.parametrize("seed", ["321", "881"])
def test_forecast_on_reference_receipts_without_settlement_data(seed):
    screen = Screen(0)
    archive = json.loads((Path(__file__).parent / "records" / "reference_20.json").read_text())
    label = archive["home_of_screen"]
    sent = archive["runs"][seed]["sent"]
    received = np.array(
        [[sent[f"{label[j]},{label[i]}"] for j in peers] for i, peers in enumerate(screen.across)],
        dtype=np.int64,
    ).transpose(2, 0, 1)
    incoming = wave.incoming_signs(screen, received[0])
    first, second = received[:2].sum(axis=2)
    prediction = wave.forecast(screen, incoming, first, second)
    assert np.array_equal(prediction[3:], received[2:])
    assert not np.array_equal(prediction[3:], 3 * received[1:-1])


def test_inverse_recovers_all_words_and_detects_one_lost_unit():
    screen = Screen(2)
    signs, _, deposits = law.settle(screen, law.opening(screen, 881))
    records = [law.start(screen, deposits)]
    for _ in range(wave.TICKS):
        records.append(law.step(screen, signs, records[-1]))
        assert np.sum(records[-1] ** 2) == 9 * np.sum(records[-2] ** 2)
    incoming = wave.incoming_signs(screen, records[1])
    recovered = records[-1]
    for expected in reversed(records[:-1]):
        recovered = wave.previous(screen, incoming, recovered)
        assert np.array_equal(recovered, expected)
    damaged = records[-1].copy()
    damaged[0, 0] += 1
    with pytest.raises(ValueError, match="integer predecessor"):
        wave.previous(screen, incoming, damaged)


def test_disagreement_on_a_sign_is_detected():
    screen = Screen(0)
    signs, _, deposits = law.settle(screen, law.opening(screen, 321))
    first = law.step(screen, signs, law.start(screen, deposits))
    first[0, 0] *= -1
    with pytest.raises(ValueError, match="first signs"):
        wave.incoming_signs(screen, first)
