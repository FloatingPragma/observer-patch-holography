"""Independent vacancy recurrence and exhaustive checks of the disjoint block supports."""

from itertools import combinations, product
import json

from mpmath.ctx_iv import MPIntervalContext

from . import occupancy as o


WORDS = set(combinations(range(24), 3))


def test_all_cuts():
    # Full partitions also cover gapped blocks inside the aperture.
    for h in range(1, 9):
        possible = set()
        for a, b in combinations(range(1, 24), 2):
            if min(a, b - a, 24 - b) >= h:
                possible.update(product(range(a), range(a, b), range(b, 24)))
        assert possible == {w for w in WORDS if o.possible(w, h)}
        if h >= 2:
            assert all(i > 0 or j > 1 for i, j, k in possible)
        else:
            assert possible == WORDS
        # If the outer blocks may extend arbitrarily, reserve h sites beginning
        # at i+1 or later, accommodating j strictly between i and k.
        for i, j, k in WORDS:
            fits = any(lo <= j < lo + h for lo in range(i + 1, k - h + 1))
            assert fits == (k - i > h)


def test_probabilities():
    ref = json.loads((o.HERE / "occupancy.json").read_bytes())
    assert o.read() == ref
    iv = MPIntervalContext()
    iv.dps = 48
    # Evaluate right-to-left vacancy products using squared moduli only.
    t = (5 + iv.sqrt(6)) / 2
    charge = [t - 1, t]
    den = [iv.mpf("2.25") + a * a for a in charge]
    tag = (1, den[0] / den[1])
    vacancy = [
        [
            (iv.mpf(2 * j - 3) ** 2 / 4 + a * a) / b
            for a, b in zip(charge, den, strict=True)
        ]
        for j in range(4)
    ]
    weights = {}
    for w in WORDS:
        q = iv.mpf(1)
        j = 3
        for x in reversed(range(24)):
            if x in w:
                q *= tag[x % 2]
                j -= 1
            else:
                q *= vacancy[j][x % 2]
        assert j == 0 and q > 0
        weights[w] = q
    total = sum(weights.values())

    def verify(row, predicate):
        event = [weights[w] for w in WORDS if predicate(*w)]
        assert len(event) == row["words"]
        lo, hi = row["bounds"]
        if event:
            p = sum(event) * ref["denominator"] / total
            assert lo < p and p < hi and hi - lo == 1
        else:
            assert lo == hi == 0

    verify(ref["one_per_eight"], lambda i, j, k: (i // 8, j // 8, k // 8) == (0, 1, 2))
    verify(ref["one_in_first"], lambda *w: sum(x < 8 for x in w) == 1)
    verify(ref["first_pair"], lambda i, j, k: j == 1)
    for h, row in enumerate(ref["widths"], 1):
        verify(row["short_span"], lambda i, j, k: k - i <= h)
        # No allowed left block, no allowed right block, or no room for the middle.
        verify(
            row["outside_all_partitions"],
            lambda i, j, k: j < h or j >= 24 - h or max(h, i + 1) + h > min(k, 24 - h),
        )
