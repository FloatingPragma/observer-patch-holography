"""c1 adjoint on two naturally charged leaves. All exponents in exact rational units."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse

import numpy as np

from ....electric import repair_terms
from ..dressed_charge.fork import JOURNAL, source

PAIRS = ((86, 217), (2773, 2775))


def observations(archive):
    wiring, _ = source(archive)
    with np.load(JOURNAL) as data:
        for a, b in PAIRS:
            r, s = data["primary_rows"][[a, b]]
            e, f = data["electric"][[a, b]]
            i, j = r[3], s[3]
            assert list(wiring["peers"][b][wiring["enrolled"][b]]) == [a]
            assert wiring["peers"][a, i] == b and wiring["back"][a, i] == j
            assert (r[0], s[0], r[1], s[1]) == (2, 0, 1, 1)
            assert (e[i], f[j], e[6], f[6]) == (3, -3, 0, -3)
            print(
                a,
                int(i),
                int(data["mouths"][a, i]),
                b,
                int(j),
                int(data["mouths"][b, j]),
            )


def echo(n, lower=0, upper=0, double=0, pair_cost=0):
    # W* step W. Each word and each collar contributes its actual
    # squared amplitude. A common hold of the inputs prices the phase.
    terms = repair_terms(6, 0)
    assert len(terms) == 4
    out = Counter()
    for branch in product(terms, repeat=n):
        phase = F(0)
        weight = F(1)
        hits = 0
        for t in branch:
            assert sorted((t.left, t.right)) == [4, 5]
            assert t.flux == 3 * (t.right == 5)
            phase += F(t.flux**2, 36) + lower + upper - double
            weight *= F(t.amplitude) ** 2
            hits += int(t.right == 5)
        if hits == 2:
            phase += pair_cost
        out[hits, phase] += weight
    assert sum(out.values()) == 1
    return out


def test_echo():
    assert echo(1) == {(0, 0): F(1, 2), (1, F(1, 4)): F(1, 2)}
    assert echo(2) == {(0, 0): F(1, 4), (1, F(1, 4)): F(1, 2), (2, F(1, 2)): F(1, 4)}
    for n in (1, 2):
        # Independent U control at zero cannot resolve the L,D offset.
        assert echo(n, lower=1, double=1) == echo(n, lower=2, double=2) == echo(n)
        assert echo(n, lower=1) != echo(n)
        for (hits, gap), p in echo(n).items():
            assert gap - F(hits, 4) == 0
    # Sensitivity only. A two-leaf phase is supplied on the control.
    assert echo(2, pair_cost=F(1, 8))[(2, F(5, 8))] == F(1, 4)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    observations(p.parse_args().archive)
    test_echo()
    for n in (1, 2):
        print(n, echo(n))
