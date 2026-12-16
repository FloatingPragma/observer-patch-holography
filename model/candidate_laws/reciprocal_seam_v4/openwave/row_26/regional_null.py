"""Two hidden stationary changes and the two active price distributions."""

from itertools import combinations
import json
from math import gcd
from pathlib import Path

import numpy as np

from ..row_23 import neutral_balance as nb
from .crossing_bit import INPUTS, matched

OUT = Path(__file__).with_suffix(".json")
R = nb.ID[::-1]
STOPS = ((nb.ID, (1, 3)), (nb.B, (0, 2, 4)))


def directions():
    """Primitive integer tangent orthogonal to complement, and complement."""
    d = matched().transpose()
    p = nb.flat([nb.P[1], nb.P[2], R], 2) * d.transpose()
    assert (
        p.rank() == 3 and (nb.flat([nb.P[1], nb.P[2]], 2) * d.transpose()).rank() == 2
    )
    row = (nb.kernel(p) * d).tolist()[0]
    divisor = gcd(*row)
    real, imag = np.array([int(a) // divisor for a in row]).reshape(2, 20, 20)
    v = real + 1j * imag
    if np.vdot(nb.P[1] @ nb.P[3], v).real < 0:
        v = -v
    assert np.vdot(v, v) == 16320 and np.vdot(v, R) == 0
    return v, R


def count_effects(links):
    """Collect the coefficients of the generating function of the odd count."""
    bins = [nb.ID]
    for i in links:
        p = nb.P[i]
        hit = [b @ p for b in bins]
        bins = [b - h for b, h in zip(bins, hit, strict=True)] + [0 * p]
        for j, h in enumerate(hit, 1):
            bins[j] += h
    return np.array(bins)


def receipt():
    v, r = directions()
    for a in (v, r):
        assert np.array_equal(a, a.conj().T) and not a.trace()
        assert np.array_equal(nb.F @ a, a @ nb.F) and np.vdot(nb.Q, a) == 0
    rows = []
    rates = []
    for g, links in STOPS:
        at = [g @ a @ g.conj().T for a in (v, r)]
        # Equal complete diagonal, and equal reduced operators on every triple.
        for a in at:
            assert not np.any(np.diag(a))
            for sites in combinations(range(6), 3):
                assert all(np.vdot(a, b) == 0 for b in nb.basis(sites))
            assert all(np.vdot(a, b) == 0 for b in nb.basis((0, 1, 4, 5)))
        effects = count_effects(links)
        assert np.array_equal(sum(effects), nb.ID)
        rates.extend(nb.pull(g, e) for e in effects)
        block = {}
        for key, a in zip(("blank_out_of_20", "V0", "R"), [nb.ID, *at], strict=True):
            values = [np.vdot(a, e) for e in effects]
            block[key] = [int(z.real) for z in values]
            assert values == block[key]
        rows.append(block)
    d = matched()
    assert (nb.flat(rates, 2**10) * d).rank() == 4
    return dict(
        manifest=json.loads(INPUTS.read_bytes())["manifest"],
        order="number of odd signs, increasing from zero",
        B=rows[0],
        A=rows[1],
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
