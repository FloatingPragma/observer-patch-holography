"""Public evidence for the unmarked, simultaneous comparison."""

from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from model.evaluation.scorecard import check_card
from . import instrument, law
from .run import SEEDS, release


def test_scorecard():
    card = Path(__file__).with_name("SCORECARD.md").read_text()
    check_card(card, archived=True)
    assert card.count("| Deferred |") == 31


def test_complete_response():
    data = instrument.check()
    assert (data["dimension"], data["centre"]) == (12, 1)
    assert data["turns"] == 60 and data["brackets"] == 144
    assert data["checked_bins"] == 4056 and data["margin_floor"] > 0


def test_competing_hold_family():
    # A full extra phase at the registered exposure is invisible. At half
    # the exposure the phase reverses the two real columns at port zero.
    hold = instrument.P - instrument.phi
    for i, gen in enumerate(instrument.D):
        other = gen + (i == 0) * (2j * np.pi / hold) * np.eye(13)
        assert (np.trace(other) != 0) == (i == 0)
        for sign in (-1, 1):
            for fraction in (0, 0.5, 1):
                t = sign * fraction * hold
                native = instrument.act(np.eye(12)[i], np.eye(13)[:, :2], t)
                alternative = expm(other * t)[:, :2]
                factor = -1 if i == 0 and fraction == 0.5 else 1
                assert np.max(abs(alternative - factor * native)) < 1e-11
                assert np.array_equal(
                    np.rint(instrument.gain * alternative.real),
                    factor * np.rint(instrument.gain * native),
                )


@pytest.mark.parametrize(
    "seed, counts", zip(SEEDS, [(165, 753), (110, 860)], strict=True)
)
def test_replay(seed, counts):
    for (stats, logs), n, ballots in zip(release(seed), (20, 80), counts, strict=True):
        assert stats["homes"] == n and stats["matched_release"]
        assert stats["diagnostic"]["audited_ballots"] == ballots
        assert stats["diagnostic"]["accept"] == (12 if n == 20 else 42)
        assert stats["n_prefixes"] == (120 if n == 20 else 920)
        assert len(law.read(logs[3])) == 3 * n
        assert stats["at_home_3"][0][0] == (1 if n == 20 else 8)


def test_duplicate_control():
    book = {}
    k = (6, 0)
    assert law.receive(book, k, (1, 1))
    assert not law.receive(book, k, (1, 1))
    with pytest.raises(ValueError, match="inconsistent"):
        law.receive(book, k, (-1, -1))


def test_effects_on_all_boundary_pairs():
    from .quantum import check

    five, six = check(5), check(6)
    assert (five["rank"], six["rank"]) == (9, 16)
    assert (five["positive"], six["positive"]) == (12, 132)
    assert five["entries"] + six["entries"] == 22464
    assert 0.29774 < five["minimum_error"] < 0.29775
