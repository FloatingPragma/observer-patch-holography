"""Which fixed deterministic summaries of the three live signs resolve both cuts?"""

import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import layer_current as source, live_partitions as p

OUT = Path(__file__).with_suffix(".json")
SWAP = [0, 2, 1, 3, 4, 6, 5, 7]


def changes():
    """Columns D at 0 and 2, V0 and U, all multiplied by 32."""
    n = source.n
    d = 2 * (source.prepare(1) - source.prepare(-1))
    v, u = p.reg.directions()
    assert all(np.array_equal(n.F @ h, h @ n.F) for h in (v, u))
    directions = np.array([d, n.F @ d @ n.F.conj().T, v, u])
    effects = p.live.questions()
    # All turns, preparations and projectors here have small dyadic entries.
    rates = 32 * np.einsum("aij,bji->ab", effects, directions)
    assert np.array_equal(rates, rates.real.astype(np.int64))
    assert not rates.sum(axis=0).any()
    assert np.array_equal(2 * np.trace(effects, axis1=1, axis2=2), p.live.BLANK)
    return rates.real.astype(np.int64)


def screen(dy):
    # Interval bounds in units of 1/100000, first field then colour.
    a = 2 * (1 + 1 / arb(5).sqrt()) / 3
    bounds = {"nonzero": [1569, 437], "positive": [2076, 437]}
    counts = dict(all=0, nonzero=0, positive=0)
    clean = [[0, 0], [0, 0]]
    passing = []
    logs = [arb(k).log() for k in p.PRIMES]

    def slope(v):
        return sum(int(n) * x for n, x in zip(v, logs, strict=True))

    assert np.array_equal(np.array(p.live.BLANK)[SWAP], p.live.BLANK)
    for blocks in p.partitions(8):
        counts["all"] += 1
        x, y, v, u = p.powers(blocks, dy)
        hidden = not v.any() and not u.any()
        if hidden:
            clean[int(x.any())][int(y.any())] += 1
            # Exchange the last two signs, including in the partition.
            swapped = p.powers(blocks, dy[SWAP])
            assert not swapped[2:].any() and np.array_equal(2 * y, swapped[0])
        if not x.any():
            continue
        first = slope(x)
        assert not first.contains(0)
        ratio = slope(y) / first
        for key in ("nonzero", "positive"):
            if key == "positive" and first < 0:
                continue
            counts[key] += 1
            for target, margin in zip((2, 3 * a - 1), bounds[key], strict=True):
                assert abs(ratio + target) * 100000 > margin
        if hidden and first > 0:
            passing.append([list(b) for b in blocks])
    return dict(
        counts=counts,
        gap_lower_per_100000_field_colour=bounds,
        clean_by_nonzero_0_then_2=clean,
        clean_positive_at_0=passing,
    )


def receipt():
    dy = changes()
    with ctx.workprec(128):
        return dict(
            source="layer_current.json",
            protocol="live_overlap.json",
            blank_out_of_40=p.live.BLANK,
            changes_times_32=dict(
                zip(("D0", "D2", "V0", "U"), dy.T.tolist(), strict=True)
            ),
            **screen(dy),
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
