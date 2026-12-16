"""All sharp, disjoint nonzero currents with integral return on their support."""

from collections import Counter
from itertools import combinations, product

from ...dynamics import CHARGE_THIRDS
from . import face_price as fp


def test_integral_firing_returns():
    # Disjoint endpoints make every combination realizable with fresh stocks.
    # This allows reassignment, unlike the fixed settled charge trial.
    q = set(CHARGE_THIRDS[:6])
    jumps = {b - a for a in q for b in q if b != a}
    assert jumps == {-4, -3, -1, 1, 3, 4}
    rows = fp.incidence()
    areas = fp.pulse.field.survey()[0]["areas"]
    twice = [2 // areas[f] for f in fp.pulse.FACES]
    assert twice == [2, 2, 1, 2, 2, 2]
    # -18 times the returned electric contrast per unit outgoing jump.
    H = {
        (a, b): sum(x * y * t for x, y, t in zip(u, v, twice, strict=True))
        for a, u in rows.items()
        for b, v in rows.items()
    }
    counts, hits = Counter(), {}
    for k in range(1, len(fp.pulse.field.rm.NAMES) // 2 + 1):
        for links in combinations(rows, k):
            if len(set("".join(links))) != 2 * k:
                continue
            block = [[H[a, b] for b in links] for a in links]
            for j in product(jumps, repeat=k):
                counts[k] += 1
                y = tuple(sum(c * d for c, d in zip(r, j, strict=True)) for r in block)
                if any(v % 18 for v in y):
                    continue
                # 1944 times corrected energy. Only the firing links enter.
                price = sum(x * v for x, v in zip(j, y, strict=True))
                assert price > 0
                hits[links, j] = (tuple(-v // 18 for v in y), price)
    assert counts == {1: 60, 2: 1152, 3: 7776, 4: 15552}
    assert sum(counts.values()) == 24540
    assert hits == {
        (links, (3 * s, 3 * s * t)): ((-s, -s * t), 108)
        for links, t in [(("GA", "BK"), 1), (("EH", "DL"), -1), (("BK", "DL"), -1)]
        for s in (-1, 1)
    }
