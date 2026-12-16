"""Completion-count changes from two retained exterior labels."""

import json
from pathlib import Path

from flint import arb, ctx, fmpz_mat
import numpy as np

from . import exterior_pair as ep

OUT = Path(__file__).with_suffix(".json")


def lift(d):
    a = np.block([[d.real, -d.imag], [d.imag, d.real]])
    assert np.array_equal(a, np.rint(a))
    return fmpz_mat(a.astype(int).tolist())


def spectrum(d):
    ep.check(d)
    roots = lift(d).charpoly().complex_roots()
    assert len(roots) == 20 and all(k == 2 and x.imag.contains(0) for x, k in roots)
    plus = [x.real for x, k in roots if x.real > 0]
    minus = [-x.real for x, k in roots if x.real < 0]
    assert len(plus) + len(minus) == 20

    def h(row):
        z = sum(row)
        return -sum((x / z) * (x / z).log() for x in row)

    lo, hi = arb(ep.LOW), arb(ep.HIGH)
    gain = h([hi, 1 - hi]) - h([lo, 1 - lo]) + (hi - lo) * (h(plus) - h(minus))
    return gain, (hi - lo) / sum(plus)


def ranks(t):
    e = ep.src.histories(2, (0, t))
    return [lift(x * 2**16).rank() // 2 for x in e]


def least(gap, tv):
    if tv.is_zero():
        return None
    y = gap / tv
    k = int(y.exp().ceil().unique_fmpz())
    assert arb(k - 1).log() < y < arb(k).log()
    return str(k)


def trial(d, t):
    effects = ep.src.histories(2, (0, t))
    # Differences are proportional to (+1,-1,-1,+1).
    raw = np.einsum("aij,ji->a", effects, d)
    assert raw[0].imag == 0 and np.array_equal(raw, raw[0] * np.array([1, -1, -1, 1]))
    with ctx.workprec(512):
        s, scale = spectrum(d)
        dp = 2 * arb(float(raw[0].real)) * scale
        tv = abs(dp)
        return dict(
            repeat_change=float(dp),
            tv=float(tv),
            max_binary=float(tv * arb(2).log()),
            minimum_K=least(s, tv),
            minimum_K_beyond_bit=least(s - arb(2).log(), tv),
        )


def receipt():
    d = ep.differences()
    return {
        str(t): dict(ranks=ranks(t), arms={k: trial(x, t) for k, x in d.items()})
        for t in (1, 5)
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
