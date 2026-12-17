"""All 31 cuts, sharp controls and the registered undisturbed v5 motion."""

import json
from fractions import Fraction
from math import sqrt
from pathlib import Path

import numpy as np

from . import colour_guard as c


def test_registered_lines():
    receipt = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    end = json.loads(Path(c.end_watch.__file__).with_suffix(".json").read_bytes())
    run = c.report()
    assert receipt["manifest"] == end["manifest"]
    for arm in c.end_watch.LOW:
        raw = receipt.pop(arm)
        np.testing.assert_allclose(run.pop(arm), raw, atol=3, rtol=0)
        h, t, b, y = np.asarray(raw).T / receipt["unit"]
        np.testing.assert_allclose(
            y, np.asarray(end[arm]["terminal"]) / end["unit"], atol=3e-9, rtol=0
        )
        assert min(t) - 1e-5 > 0.1655
        assert min(b - h / 2) - 1.5e-5 > 0.208
        assert max(y) + 1e-5 < c.end_watch.LOW[arm] + 0.0005
    assert json.loads(json.dumps(run)) == receipt


def test_two_terminal_settings_and_split_control():
    f, tag = c.certificate()
    d = c.sign([0, 2, 4]) * c.sign([1, 3, 5])
    # Two independent alternating triples saturate the cap and pass both balances.
    assert d @ d == 36 and (d @ f) ** 2 * 2 == 36 * 1152
    assert (d[tag] @ d[tag]) * 6 == 36
    fourier = np.exp(2j * np.pi / 3 * (c.WORDS @ c.WORDS.T % 3)) / 27
    np.testing.assert_allclose(np.linalg.norm(fourier @ d), 6, rtol=0, atol=1e-12)
    # A complete sharp copy preserves all ordinary answers, but destroys balance
    # in the Fourier basis. The wrong rate is independent of the original word.
    assert Fraction(3**6 - len(c.WORDS), 3**6) == Fraction(71, 81)
    np.testing.assert_allclose((abs(fourier) ** 2).sum(0), 10 / 81, rtol=0, atol=1e-14)


def test_uncertainties():
    gap = c.end_watch.SEPARATION
    assert gap == 0.034 and c.end_watch.CROSS == 1e-6
    leakage = 0.001 / 0.4
    assert 1 - 1 / sqrt(3) > 0.4
    w = 0.0224
    for low in c.end_watch.LOW.values():
        assert (0.0005 + 1e-6 + leakage * (low + gap)) / gap < w
    assert 2 * (0.208 - sqrt(w)) > 0.116
    assert (sqrt(0.1655 * (1 - w)) - sqrt((1 - 0.1655) * w)) ** 2 > 0.0704
    # A direct two-setting test at an arbitrary held stop, without delayed filtering.
    assert (sqrt(0.1655) - sqrt(leakage)) ** 2 * 3 > 0.604 / 2
