"""An exchange must come from earlier local readings and balance its bank."""

import numpy as np
import pytest

from ..unison import observer
from ..unison_loom.circuit_work.release import compare as same
from .audit import compare, decode, predict, trace, two
from .material import transfer
from .mechanics import recoil, propagate
from .release import trial


def test_local_price_and_direction():
    for a in range(1, 21):
        for b in range(1, 21):
            for bank in (0, 1, 2, 3, 7):
                pair = transfer(a, b, bank)
                assert pair == transfer(a, b, bank, True) == predict(a, b, bank, 1)
                f, g = pair
                assert predict(b, a, bank, -1) == (-f, g)
                assert f - g <= bank and (a + f) * (b - g) == a * b
                # A rejection rules out every higher affordable factor.
                if not f:
                    assert not any(
                        a * b % u == 0 and u + a * b // u <= a + b + bank
                        for u in range(a + 1, a + b + bank)
                    )


def test_stopping_and_starting_again():
    # The first kick slows a moving carrier, returning one ticket.
    assert transfer(1, 4, 0) == (1, 2)
    assert transfer(2, 2, 0) == (0, 0)
    assert transfer(2, 2, 1) == (2, 1)
    assert two([(1, 2), (2, 1)]) == (5, -3, 16)
    assert two([(-1, 2), (-2, 1)]) == (5, 3, 16)
    assert recoil([(1, 2), (-2, 1)]) is None
    # Zero cumulative change, then an independent measurement.
    hits = [(1, 2), (-2, 1), (1, 2), (2, 1), (0, 0)]
    assert recoil(hits) == (3, 5, -3)
    assert list(propagate(5, -3, hits)) == [(5, -3), (4, 0), (5, -3), (4, 0), (5, 3)]
    with pytest.raises(ArithmeticError):
        list(propagate(5, -3, [(1, 1)]))


def test_matched_law_and_control():
    arms = {}
    for active in (False, True):
        for drive in (-1, 1):
            main = trial("spindle", 1, 6092, drive, active)
            other = trial("spindle", 1, 6092, drive, active, reverse=True)
            same(main, other, hands=True)
            loom = trial("loom", 1, 6092, drive, active)
            same(main, loom, hands=False)
            first, tab, _, _ = observer.delivered(*main, who=0, corner_bundle=True)
            last, second, _, _ = observer.delivered(*loom, who=79, corner_bundle=True)
            result = trace(decode(first, tab), active)
            assert trace(decode(last, second), active) == result
            assert result["counts"]["next_period"] > 0
            arms[drive] = result
            # A different field with a frozen lab must fail the active
            # reader when there is a measured nonzero transaction.
            altered = {**tab, "close": -tab["close"]}
            if active:
                assert result["counts"]["silent_loss"] > 0
                with pytest.raises(ArithmeticError, match="bank"):
                    trace(decode(first, altered), True)
            else:
                assert np.array_equal(tab["lab"], second["lab"])
                assert not result["counts"]["period_change"]
        summary, _ = compare(arms[-1], arms[1], active)
        assert bool(summary["different_home"]) == active
