"""Audit message decisions independently of the sender's list and the pilot age."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra.identification import messages, ranging


def test_arbitrary_binary_emissions_and_the_two_invisible_slots():
    # Deliberately overlapping large tails, arbitrary local transmissions.
    n = 23
    t = np.arange(n)
    own = 3. * (-1.)**t
    incoming = np.r_[0., 0., 4., 7.*np.cos(t[3:])]
    sent = np.where(t % 3, 0., 17.)
    values = np.zeros((n, 2, 2))
    values[:, :, 1] = sent[:, None] * np.array([1., -1.])
    remote = np.isin(t, [0, 1, 4, 9, 10, 11, 12, 20, 21, 22]).astype(float)
    expected = (np.flatnonzero(remote[:-2])+3).tolist()
    signal = np.convolve(remote, incoming)[:n]
    remote[-2:] = 0.
    np.testing.assert_array_equal(signal, np.convolve(remote, incoming)[:n])
    values[:, 0, 0] = signal + np.convolve(sent, own)[:n] + 1.99*(-1.)**t
    assert messages.decode(values, own, incoming)["hits"] == expected
    for end in range(1, n+1):
        result = messages.decode(values[:end], own, incoming)
        assert result["hits"] == [x for x in expected if x <= end]
        assert result["peak_error"] == pytest.approx(1.99)
    with pytest.raises(ValueError, match="expired"):
        messages.decode(values, own, incoming[:-1])
    values[1, 1, 1] += 1
    with pytest.raises(ValueError, match="unpaired"):
        messages.decode(values, own, incoming)


def test_equal_distance_to_two_binaries_has_no_strict_certificate():
    values = np.zeros((4, 2, 2))
    values[2, 0, 0] = 2.
    result = messages.decode(values, np.zeros(4), np.array([0., 0., 4., 0.]))
    assert result["peak_error"] == result["threshold"]


def test_corrupt_repeat_cannot_supply_a_message(tmp_path):
    with np.load(messages.EXCERPTS, allow_pickle=False) as data:
        traces = dict(data)
    traces["9804"][1, 0, 0] += .01
    path = tmp_path / "rates.npz"
    np.savez(path, **traces)
    faces = np.asarray(receive.load(1804)[0]["faces"])
    with pytest.raises(ValueError, match="changed detector readings"):
        list(messages.histories(faces, path))


def test_age_without_start_count_and_gain_does_not_break_a_tie():
    reference = np.array([0., 0., 1., 3., -2., 9., 7., 8., 1.])
    result = ranging.read_age(8*reference[1:5], reference)
    assert result["age"] == 5 and result["margin"] > 0
    assert ranging.read_age(np.zeros(4), reference)["age"] is None
    assert ranging.read_age(reference[1:5], np.tile(reference, 2))["margin"] == pytest.approx(0)


def test_both_homes_through_every_stop_and_mute():
    here = Path(__file__).parent
    faces = np.asarray(receive.load(1804)[0]["faces"])
    with np.load(here / "launch.npz", allow_pickle=False) as data:
        readings = messages.replay(faces, data["response"])
    saved = json.loads((here / "messages.json").read_bytes())
    assert saved["training"] == json.loads((here / "ranging.json").read_bytes())["training"]
    attempts = dict(messages.attempts())
    assert readings.keys() == saved["bookings"].keys() == {*attempts, "active", "muted"}
    assert len(attempts) == 8
    for name, result in readings.items():
        record = saved["bookings"][name]
        assert result["samples_sha256"] == record["samples_sha256"]
        if name in attempts:
            booked = attempts[name]
            assert result["writes"] == booked["duration"]
            for key in ("home", "relay"):
                assert result["active"] == booked["receipts"][key]["active_sha256"]
        for role, first, sent in (("home", 179, 174), ("relay", 176, 177)):
            row = result[role]
            count = 4 if name == "muted" and role == "home" else 5
            assert row["matches"] and row["delay"] == 2
            assert row["peak_error"] < row["threshold"] - 211
            assert row["peak_error"] == pytest.approx(record[role]["peak_error"], abs=1e-6)
            assert row["hits"] == [first+4*i for i in range(count) if first+4*i <= result["writes"]]
            assert row["hits"] == record[role]["hits"]
            assert [v["age"] for v in row["clock"]] == [t-96 for t in row["hits"]]
            assert [v["age"] for v in row["launch_clock"]] == [t-97 for t in row["sent"]]
            assert row["sent"] == [t for t in range(sent, sent+20, 4)
                                   if t <= result["writes"] and not (name == "muted" and t == 193)]
    assert readings["active"]["home"]["old_threshold_hits"] == [180, 184, 188, 192]
    assert readings["muted"]["relay"]["previous_count"] == 8
    extras = sum(readings[name][role]["previous_count"] - 5
                 for name in ("9804", "13804") for role in ("home", "relay"))
    assert extras == 1523
