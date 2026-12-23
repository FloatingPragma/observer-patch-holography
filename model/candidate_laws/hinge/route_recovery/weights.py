"""Local gain and hidden ring shares on the existing two-ring receipts."""

from fractions import Fraction

import numpy as np


def check_gain(screen, rows):
    """Find four actual scattering events. Read replies at the receiving homes."""
    changes = rows - rows[0]
    for t, incoming, outgoing in (
        (1, (0, 0, 3), (3, 6, 6)),
        (1, (0, 3, 3), (3, 3, 12)),
        (1, (-3, 0, 3), (0, 9, 9)),
        (2, (0, 0, 6), (6, 12, 12)),
    ):
        words = changes[:, t]
        match = np.all(np.sort(words) == incoming, axis=-1)
        match |= np.all(np.sort(-words) == incoming, axis=-1)
        trial, home = np.nonzero(match)
        assert trial.size
        replies = changes[trial[:, None], t + 1, screen.across[home], screen.back[home]]
        assert np.all(np.sort(np.abs(replies)) == outgoing)


def check_balance(inputs, out, labels):
    """Infer a sign fraction from preserving the first ring's share, when possible."""
    first = list(labels[0])

    def share(words):
        return Fraction(int(words[first] @ words[first]), int(words @ words))

    separated = []
    for x, (plus, minus) in zip(inputs[1:], out[1:], strict=True):
        # The inputs are binary and both selected replies are in units of three.
        assert max(abs(plus).max(), abs(minus).max()) <= 3
        before, yes, no = map(share, (x, plus, minus))
        if yes == no:
            assert before == yes
            continue
        fraction = (before - no) / (yes - no)
        assert fraction == Fraction(23, 30)
        assert yes + no != 2 * before
        assert (plus @ plus, minus @ minus) == (23, 7)
        separated.append(tuple(x))
    assert len(set(separated)) == len(separated) == 4
    assert all(sum(x) == 3 for x in separated)
