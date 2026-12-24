"""Identify two wave reports even when the native hand gives identical bins."""

from flint import fmpq as Q
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from . import journal, kernel, native_hand, prepare, single, trial
from .anticipate import opposite


def identify(cal, held):
    """Known gain. A sum and a pair of differences make separate decisions."""
    first, second = cal
    _, _, sums = single.sums(sum(first) / 7, sum(second) / 7, 32)
    _, _, u, p, r = single.differences(
        3 * first - sum(first), 3 * second - sum(second), 32
    )
    low, a, b = single.project(held, u)
    ls = [i for i, x in enumerate(sums) if abs(low - x) <= 3 * single.EPS / 7]
    hs = [
        i
        for i, (x, y) in enumerate(zip(p, r, strict=True))
        if abs(a - x) <= 2 * single.EPS and abs(b - y) <= single.EPS
    ]
    return ls, hs


def test_stopped_hand():
    s = Screen(2)
    pilot = journal.settle(s, law.opening(s, 14130481))
    first = np.array([b[0].arrivals[0][2] for b in pilot], dtype=object).reshape(
        -1, 3, 3
    ) * Q(1)
    _, original = prepare.prepare_disk(s, first, 15, 5, 0, 0)
    near = {15}
    layer = near.copy()
    reverse = original.copy()
    for d in range(1, 6):
        layer = {int(g) for h in layer for g in s.across[h]} - near
        near.update(layer)
        if d % 2:
            for h in sorted(layer):
                reverse = opposite(s, reverse, h)
    orientations = set()
    for opening in (original, reverse):
        quiet = journal.settle(s, opening)[15]
        a = sum(1 if x > 0 else -1 for x in quiet[0].arrivals[0][2][:3])
        orientations.add(a)
        for h in ((30, 44) if a == -1 else (0, 30, 44)):
            opening = opposite(s, opening, h)
        book = journal.settle(s, opening)[15]
        assert book[:3] == quiet[:3]
        assert book[3].wave != quiet[3].wave
        assert book[3].wave[::3] == quiet[3].wave[::3]
        assert book[3].dial == book[2].dial != quiet[3].dial
        words = np.array([page.wave[::3] for page in book[:4]], dtype=object) * Q(
            1, journal.UNIT
        )
        replay, _, err = kernel.release(s, opening, 4, bits=journal.BITS)
        assert np.array_equal(replay[:, 15, :, 0], words)
        cal = trial.grid(words[:2], err)
        held = trial.quantize(words[2:])
        assert np.all(abs(held - words[2:]) + err < single.EPS)
        answers = [identify(cal, row) for row in held[::-1]]
        assert answers == [([3], [3]), ([2], [2])]
        # Subtract the wave interval from the dial change before opening the traffic.
        positions = native_hand.table(s.n_homes)
        assert len(set(positions.values())) == len(positions)
        end, start = (low[0] for low, _ in answers)
        inferred = -(end - start)
        assert inferred == sum(journal.tag(w) for _, _, w in book[3].arrivals) == -1
        frozen = journal.settle(s, opening, tick=False)[15]
        assert frozen[3].dial != frozen[2].dial
        assert [p.wave for p in frozen] == [p.wave for p in book]
    assert orientations == {-1, 1}
