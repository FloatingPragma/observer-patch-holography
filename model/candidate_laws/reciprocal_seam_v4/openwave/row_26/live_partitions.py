"""All deterministic reports from one shared sign and two following signs."""

from functools import cache
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import live_overlap as live, regional_null as reg

OUT = Path(__file__).with_suffix(".json")
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def variations():
    # Four independent directions with F and R normalized to equal total Q.
    d = live.bit.launch_directions()
    v, u = reg.directions()
    h = np.array([d["F"], d["R"], v, u])
    v0 = live.n.flat([live.n.P[2], live.n.P[1]], 128)
    rounded = np.rint(6528 * h.real) + 1j * np.rint(6528 * h.imag)
    assert np.max(abs(rounded - 6528 * h)) < 1e-8
    for change in rounded:
        live.pair.check(change)
    D = live.n.flat(rounded)
    assert D.rank() == 4
    assert (v0 * D.transpose()).tolist() == [
        [128 * 6528, 0, 0, 0],
        [0, 64 * 6528, 0, 0],
    ]
    assert (live.n.flat([live.n.Q], 128) * D.transpose()).tolist() == [
        [256 * 6528, 256 * 6528, 0, 0]
    ]
    return (live.n.flat(live.questions(), 128) * D.transpose()).tolist()


def partitions(n):
    if n == 0:
        yield ()
        return
    for a in partitions(n - 1):
        yield (*a, (n - 1,))
        for j in range(len(a)):
            yield a[:j] + (a[j] + (n - 1,),) + a[j + 1 :]


@cache
def factors(n):
    result = []
    for p in PRIMES:
        c = 0
        while n % p == 0:
            n //= p
            c += 1
        result.append(c)
    assert n == 1
    return result


def powers(group, dy):
    # For entropy slopes the common log(40) term drops out.
    v = np.zeros((4, len(PRIMES)), dtype=np.int64)
    for block in group:
        m = sum(live.BLANK[i] for i in block)
        dv = dy[list(block)].sum(axis=0)
        v -= dv[:, None] * np.array(factors(m))
    return v


@cache
def sign(coeffs):
    if not any(coeffs):
        return 0
    value = sum(int(n) * arb(p).log() for p, n in zip(PRIMES, coeffs, strict=True))
    assert not value.contains(0)
    return 1 if value > 0 else -1


def screen():
    dy = np.array(variations(), dtype=np.int64)
    assert not dy.sum(axis=0).any() and not dy[:, 3].any()
    assert np.max(abs(dy)) < 10**8
    count, clean, nonzero, positive = 0, 0, 0, 0
    passes = []
    with ctx.workprec(128):
        for group in partitions(8):
            count += 1
            f, r, v, u = powers(group, dy)
            if v.any() or u.any():
                continue
            clean += 1
            if not (f.any() or r.any()):
                continue
            nonzero += 1
            if sign(tuple(f)) <= 0:
                continue
            positive += 1
            if sign(tuple(2 * r - f)) < 0:
                continue
            assert sign(tuple(r - f)) > 0
            passes.append(group)
    return dict(
        all=count,
        blind_to_both=clean,
        responsive=nonzero,
        positive_F=positive,
        nonnegative_weight_candidates=passes,
    )


def near_miss():
    with ctx.workprec(128):
        t = (arb(19) / 18).log()
        f = 7 * t / 2
        r = (arb(6).log() - 5 * t) / 8
        assert r - f > arb(94) / 100000
        return {k: round(float(x), 12) for k, x in dict(F=f, R=r, ratio=r / f).items()}


def receipt():
    return dict(source="live_overlap.json", screen=screen(), near=near_miss())


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
