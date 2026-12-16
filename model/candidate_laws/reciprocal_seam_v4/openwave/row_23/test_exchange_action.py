"""Full native-sector identities, position/return predictions and a blind sign control."""

import json

import numpy as np
import pytest

from ..row_27 import material_ping as ping
from . import exchange_action as e


def test_every_registered_column_and_wall():
    # Build each generator on the actual eleven-holder charge sector.
    sector = e.push.guide(e.push.E, True)
    words = np.asarray(sector.words)[:, [sector.owners.index(h) for h in e.push.E]]
    pos = np.arange(e.N)
    for name in (2, 5):
        m = words == name
        diagonal = m @ ((-1.0) ** pos) / 2
        current = np.zeros((len(m), len(m)), complex)
        by_word = {tuple(word): k for k, word in enumerate(words)}
        for k, word in enumerate(words):
            i = word.tolist().index(name)
            for j in range(i + 1, e.N):
                if word[j] != name:
                    other = word.copy()
                    other[i], other[j] = word[j], word[i]
                    other_index = by_word[tuple(other)]
                    current[k, other_index], current[other_index, k] = -0.5j, 0.5j
        for t, turn in enumerate(e.push.turns(e.push.E, True)):
            start = (-1) ** t * np.diag(diagonal)
            wait = 10 if t == 0 else 0
            after = turn.conj().T @ (current - start) @ turn
            np.testing.assert_allclose(
                after,
                current + start - (-1) ** t * np.diag(m[:, wait].astype(float)),
                rtol=0,
                atol=2e-13,
            )


def test_first_rates_versus_direct_material_forecasts():
    assert e.push.E == ping.E
    for ray in (1, -1, 1j, -1j):
        rows = [e.local(8 - 2 * d, ray=ray)[0] for d in range(1, 5)]
        for d, row in enumerate(rows, 1):
            expected = row["crossed"]
            np.testing.assert_allclose(
                row["outward"], [expected, -expected], atol=1e-13, rtol=0
            )
            assert row["after"][2] == pytest.approx(-expected, abs=1e-13)
            if d < 4:
                pred = 2 * (4 * rows[d]["displacement"][-1] - row["displacement"][-1])
                assert pred == pytest.approx(expected, abs=1e-13)
            if ray == 1:
                h = ping.trial(9 - 2 * d, 8)["visits"][d - 1]["paired_return"]
                assert expected == pytest.approx(2 ** (d - 1) * h, abs=1e-13)
            if d <= 3:
                mirror = e.local(8, 8 - 2 * d, ray)[0]
                np.testing.assert_allclose(
                    mirror["outward"], row["outward"], rtol=0, atol=1e-13
                )
                assert mirror["after"][2] == pytest.approx(expected, abs=1e-13)


def test_before_and_after_sign_control_and_held_bit():
    h = ping.trial(5, 8)["visits"][1]["paired_return"]
    x, z = e.local(4)
    y, w = e.local(4, contact=-1)
    np.testing.assert_allclose(abs(z), abs(w), rtol=0, atol=1e-15)
    assert x["after"][2] == pytest.approx(y["after"][2])
    for row, pair, factor in ((x, z, 1), (y, w, 9)):
        np.testing.assert_allclose(
            row["outward"], np.array([2, -2]) * h * factor, rtol=0, atol=1e-13
        )
        assert e.held_bit(pair) == pytest.approx(0.5 - factor * h / 8, abs=1e-13)
    assert abs(x["displacement"][-1]) < 1e-13
    assert y["displacement"][-1] > 0.007


def test_packets_and_recognition():
    saved = json.loads(e.OUT.read_text())
    replay = e.report()
    for key in ("short", "symmetric", "packets"):
        for row, expected in zip(replay[key], saved[key], strict=True):
            for field, value in row.items():
                np.testing.assert_allclose(value, expected[field], rtol=0, atol=1e-11)
    for row in replay["packets"]:
        d = np.subtract(row["after"], row["before"])
        np.testing.assert_allclose(d[:2], [-d[2], d[2]], rtol=0, atol=1e-12)
        assert d[2] > 0.12
