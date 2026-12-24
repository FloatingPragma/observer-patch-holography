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


def infer_fractions(inputs, out, labels):
    """Solve across preparations before comparing with normalized weights."""

    def share(words, ring):
        local = words[list(ring)]
        return Fraction(int(local @ local), int(words @ words))

    # Keys are binary input masks. Only preparations with three active inputs
    # separate the fractions under hidden-sign balance on the first ring.
    counts = [int(x @ x) for x in inputs]
    rates = {}
    for mask, (x, (plus, minus)) in enumerate(zip(inputs, out, strict=True)):
        if not mask:
            continue
        assert max(abs(plus).max(), abs(minus).max()) <= 3
        before, yes, no = [share(words, labels[0]) for words in (x, plus, minus)]
        if yes == no:
            assert before == yes
        else:
            assert yes + no != 2 * before
            rates[mask] = (before - no) / (yes - no)
    assert set(rates) == {7, 11, 13, 14}

    # Additional premise: each sign's mean credit on either ring is independent
    # of the other input. Compute what this would require of isolated rings.
    def parts(mask):
        for ring in labels:
            local = mask & sum(1 << i for i in ring)
            if local and local != mask:
                yield local, ring

    for mask, p in list(rates.items()):
        for local, ring in parts(mask):
            required = counts[mask] * p * share(out[mask, 0], ring) / counts[local]
            prior = rates.setdefault(local, required)
            assert prior == required

    # Each remaining joint input contains an already determined single ring.
    for mask in range(1, len(inputs)):
        if mask not in rates:
            local, ring = next(parts(mask))
            rates[mask] = (
                counts[local]
                * rates[local]
                / (counts[mask] * share(out[mask, 0], ring))
            )

    # Check all 36 constraints, including the minus signs and unused ring.
    for mask, p in rates.items():
        assert 0 < p < 1
        for local, ring in parts(mask):
            for i, (q, r) in enumerate(((p, rates[local]), (1 - p, 1 - rates[local]))):
                active = share(out[mask, i], ring)
                assert np.array_equal(
                    out[mask, i, list(ring)], out[local, i, list(ring)]
                )
                assert counts[mask] * q * active == counts[local] * r
    return rates


def check_balance(inputs, out, labels):
    fractions = infer_fractions(inputs, out, labels)
    assert len(fractions) == 15
    for mask, p in fractions.items():
        plus, minus = out[mask]
        a, b = int(plus @ plus), int(minus @ minus)
        assert p == Fraction(a, a + b)
        if int(inputs[mask].sum()) == 3:
            assert (a, b) == (23, 7)
