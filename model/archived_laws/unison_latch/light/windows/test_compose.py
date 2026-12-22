"""Actual witness, negative controls, and the two preselected flat fits."""

import json
import numpy as np
import pytest

from ....unison_relay.echo.test_echo import compare
from . import compose


@pytest.fixture(scope="module")
def report():
    data = compose.report()
    compare(json.loads(json.dumps(data)), json.loads(compose.OUT.read_text()))
    return data


def test_current_reaches_an_unexpected_contact(report):
    screen = report["screen"]
    assert len(screen) == 32
    cases = [(r["seed"], r["e"], r["far"]) for r in screen if r["far"]]
    assert cases == [(202612914, 78, [105])]
    r = report["composition"]
    assert r["base"]["codes"] == [70, 40, 40, 40, 40]
    assert r["swap"]["codes"] == [68, 52, 68, 52, 68]
    assert r["base"]["gains"] == [0] * 5
    assert r["swap"]["gains"] == [-1, 1, -1, 1, -1]
    assert r["base"]["offers"] == r["swap"]["offers"]
    assert r["base"]["close"] - r["swap"]["close"] > 1.06


def test_cut_every_downstream_contact(report):
    chain = compose.CHAIN
    c = report["composition"]
    assert len(c["controls"]) == 8
    for trial in c["controls"]:
        i = chain.index(trial["cut"])
        assert trial["changes"] == (sorted(chain[:i]) if trial["start"] else [])
        assert trial["result"]["gains"][i:] == [0] * (5 - i)
        assert trial["difference"] == 0


def test_cover_both_inputs_and_block_each_output(report):
    c = report["composition"]
    assert len(c["crossed"]) == 4
    for r in c["crossed"]:
        expected = {4: [3, 4, 6, 5], 54: [4, 4, 5, 6]}[r["source"]]
        assert r["changes"] == sorted(compose.CHAIN)
        assert r["difference"] > 1.06
        assert r["before"]["offers"] == r["after"]["offers"]
        for probe in [r["loops_off"], r["loops_on"]]:
            assert probe["by_tol"][:2] == [expected, expected]
            assert probe["raw"] == expected
            delta = np.asarray(probe["shifts"])
            assert np.min(delta[:4, :2].max(axis=0)) > 1e-8
            blocked = 2 if r["source"] == 4 else 3
            assert not delta[:5, blocked].any()
            assert delta[5, blocked] > 1e-9
    # Test all four assignments directly, independently of angle or time units.
    for v in (0, 1):
        for end in (2, 3):
            for flag in ("loops_off", "loops_on"):
                assert any(
                    r[flag]["raw"][v] <= 4 and r[flag]["raw"][end] > 5
                    for r in c["crossed"]
                )


def test_held_out_flights_separate_the_two_flat_examples(report):
    assert len(report["flight"]) == 24
    for count in report["counts"]:
        assert count["total"] == 84 and count["isolated"] == 45
        assert count["incidence"] == 45 and count["confounded"] == 39
        assert count["gain"] == count["loop"] == 0
    for r in report["flight"]:
        for trial in r["trials"]:
            assert trial["moving"] == {"gain": 5, "loop": 7}
            assert trial["target"] == 6
