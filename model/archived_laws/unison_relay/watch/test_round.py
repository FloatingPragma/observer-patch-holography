"""Control comparisons and the two local readouts of the round trip."""

from math import acos, degrees, sqrt
import json
import numpy as np
import pytest
from ..echo.test_echo import compare
from ...unison_reply import front
from . import runs, round_runs, round_trip


def test_round():
    result = round_trip.report()
    compare(result, json.loads((runs.HERE / "round_trip.json").read_bytes()))
    theta = degrees(acos(-1 / sqrt(5)))
    geometrical = result["geometry"]
    assert geometrical["common_delay_lower"] == pytest.approx(2 * theta / 84)
    assert geometrical["prompt_lower"] == pytest.approx(4 * theta / 144)
    assert 2.7753 < geometrical["common_delay_lower"]
    # Two separate local detector comparisons and a separate route check.
    for name, send, reply in round_runs.cases():
        row = result["arms"][name]
        assert row["received_12"] == send
        assert row["received_1"] == (reply if send else 1)
        for title, enabled, route in (
            ("request", send, round_runs.OUT),
            ("answer", send * reply, round_runs.BACK),
        ):
            assert row[title] == (
                [list(k) for k in zip(route, route[1:])] if enabled else []
            )
    assert sum(a["settlement"] for a in result["arms"].values()) == 35


def test_local_words_and_offer_changes():
    arms = dict(round_runs.load())
    for key, (i, t, h) in arms.items():
        send, reply = map(int, key.split("-"))
        words = front._words(i)
        # Work backwards from each last local code using integer division.
        assert words[1, 12, -1] == (10 if send else 40)
        assert words[2, 1, -1] == (40 if send and not reply else 10)
        assert not np.any(h[0])
        assert len(h) > 3
        layout = front.field.layout(i)
        gain = front._gains(layout, words, t["lab"])
        for k, route, on in [
            (1, round_runs.OUT, send),
            (2, round_runs.BACK, send * reply),
        ]:
            expected = np.zeros(30)
            if on:
                for a, b in zip(route, route[1:]):
                    expected[round_runs.PAIRS.index(tuple(sorted((a, b))))] = (
                        1 if a < b else -1
                    )
            np.testing.assert_array_equal(gain[k], expected)
    # The reply surfaces at home 1 despite identical local input offers.
    for target, gate, k, base, flip in (
        (12, 1, 1, "0-0", "1-0"),
        (1, 12, 2, "1-0", "1-1"),
    ):
        x, y = arms[base], arms[flip]
        incidents = round_runs.belt.base.INCIDENT[target]
        for field in ("lo", "hi"):
            np.testing.assert_array_equal(
                x[1][field][k, incidents], y[1][field][k, incidents]
            )
        np.testing.assert_array_equal(x[1]["lab"][k, target], y[1]["lab"][k, target])
        assert front._words(x[0])[k, target, -1] != front._words(y[0])[k, target, -1]
        assert gate != target
    # A change at an earlier write must be detected.
    i, t, h = arms["1-1"]
    bad = t["lo"].copy()
    bad[1, 11] += 0.125
    with pytest.raises(AssertionError):
        round_trip.changed_at(arms["1-0"], (i, dict(t, lo=bad), h), 2, 9)


def test_electric_and_loop_channels():
    from . import response

    result = response.report()
    compare(result, json.loads((runs.HERE / "response.json").read_bytes()))
    assert result["send"] == result["send_with_reply"]
    for name in ("send", "answer", "no_send"):
        channel = result[name]
        assert (
            channel["changed_close"]
            == channel["transfer_edges"]
            == channel["changed_midpoint_next"]
        )
        assert not channel["changed_rings"]
        active = name != "no_send"
        assert len(channel["transfer_edges"]) == 5 * int(active)
        assert len(channel["changed_rings_next"]) == 6 * int(active)
        assert sum(channel["local_close"]) == -int(active)
        assert len(
            set(channel["corners"]) & set(channel["changed_rings_next"])
        ) == 2 * int(active)
