"""Compare nested outcome registers on the same v5 Level 202 opening."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import pairwise, product
from math import log, pi, prod
from pathlib import Path

from ..join import placement
from ..loggate.calibration import sharp

HERE = Path(__file__).resolve().parent
CENTRE = 1113
RADII = (F(3, 4), F(21, 20), F(6, 5), F(8, 5))
SCHEMES = ("changes", "own", "joint")


def sites_at(radius, centre=CENTRE):
    """Fitted distances are used only to choose subsets of the 19 homes."""
    i = placement.KEYS.index(centre + sharp.BASE)
    ds = {
        k - sharp.BASE: F(placement.d2(placement.ROWS[i], v), placement.UNIT**2)
        for k, v in zip(placement.KEYS, placement.ROWS, strict=True)
    }
    assert all(x != radius**2 for x in ds.values())
    return sorted(s for s, d in ds.items() if d < radius**2)


def read(reg, word, line, region, scheme):
    out = []
    for k, (_, u, v) in enumerate(reg["order"]):
        if u in region or v in region:
            out.append(word[k])
            if scheme == "changes":
                continue
            for i, x in enumerate((u, v)):
                if x in region or scheme == "joint":
                    out.append(int(line[2 * k + i]))
    if scheme != "changes":
        out.extend(int(line[32 + reg["sites"].index(x)]) for x in region)
    return tuple(out)


def parts(reg, words, rows, pair, region, scheme):
    keys = []
    blocks = []
    masses = set()
    for i in pair:
        public = Counter()
        for row, _, weight in rows[i]:
            public[row] += weight
        masses.update(public.values())
        seen = Counter(read(reg, words[i], row, region, scheme) for row in public)
        assert not any(set(seen) & earlier for earlier in keys)
        keys.append(set(seen))
        blocks.append(tuple(sorted(seen.values())))
    assert len(masses) == 1
    return tuple(blocks)


def power(blocks):
    """s = log(power)/(d*(d-1)) at the uniform reference, exactly."""
    a, b = blocks
    d = sum(a)
    assert d - 1 == sum(b)
    return F(prod(n ** (n * (d - 1)) for n in a), prod(n ** (n * d) for n in b))


def slope(blocks):
    d = sum(blocks[0])
    return log(power(blocks)) / (d * (d - 1))


def growth(small, large, ratio):
    """Nonzero small response and the positive flat-ball inequality, no log rounding."""
    a, b = map(power, (small, large))
    assert sum(small[0]) == sum(large[0])
    if a <= 1:
        return "zero" if a == 1 else "negative"
    if b**ratio.denominator < a**ratio.numerator:
        return "too small"
    return "passes growth only"


def partitions(n):
    """Restricted growth strings enumerate unlabelled deterministic partitions."""

    def extend(row):
        if len(row) == n:
            yield row
        else:
            for z in range(max(row) + 2):
                yield from extend((*row, z))

    yield from extend((0,))


def nested(n):
    for a, b in product(partitions(n), repeat=2):
        if len(set(zip(b, a, strict=True))) == len(set(b)):
            yield a, b


def all_nested(d, ratio):
    counts = Counter()
    stable = Counter()
    for arms in product(nested(d), nested(d - 1)):
        inner, outer = [
            tuple(tuple(Counter(x[t]).values()) for x in arms) for t in range(2)
        ]
        verdict = growth(inner, outer, ratio)
        counts[verdict] += 1
        # Every zero-field direction within an arm must then have zero slope.
        if all(len(set(col)) == 1 for z in (inner, outer) for col in z):
            stable[verdict] += 1
    return {"all": dict(counts), "first_order_constant_within_arm": dict(stable)}


def label(a):
    return ".".join(map(str, a[0])) + "/" + ".".join(map(str, a[1]))


def screen():
    reg, words, rows, digests = sharp.replay()
    pairs, _, _ = sharp.holding(words, rows)
    archive = words.index(tuple(reg["observed"]))
    regions = [sites_at(r) for r in RADII]
    assert regions[:2] == [[790, 1113], [790, 1113, 1118]]
    assert all({790, 796} <= set(z) for z in regions[2:])
    assert all(set(a) < set(b) for a, b in pairwise(regions))
    entries = []
    totals = {}
    signatures = {}
    for scheme in SCHEMES:
        levels = [Counter() for _ in regions]
        results = [Counter(), Counter()]
        for i, j, d in pairs:
            f, g = words[i], words[j]
            assert f[11] == 0 and g[11] == -3
            assert all(f[k] == g[k] for k in range(16) if k != 11)
            assert F(sum(y * y - x * x for x, y in zip(f, g, strict=True)), 18) == F(
                1, 2
            )
            cols = [parts(reg, words, rows, (i, j), s, scheme) for s in regions]
            assert all(sum(b[0]) == d for b in cols)
            if scheme == "changes":
                assert all(b == ((d,), (d - 1,)) for b in cols)
            if scheme == "joint":
                assert cols[0] == ((1, d - 1), (d - 1,))
                assert cols[1:] == [((1,) * d, (1,) * (d - 1))] * 3
            for k, b in enumerate(cols):
                levels[k][label(b)] += 1
                signatures[label(b)] = {"power": str(power(b)), "slope": slope(b)}
            for k, a in enumerate((0, 2)):
                results[k][growth(cols[a], cols[a + 1], RADII[a + 1] / RADII[a])] += 1
            entries.append([scheme, i, j, d, *map(label, cols)])
        totals[scheme] = {"readings": levels, "growth": results}
    return {
        "files": digests,
        "archive": archive,
        "centre": CENTRE,
        "cuts": dict(zip(map(str, RADII), regions, strict=True)),
        "electric_price_rise": "1/2",
        "signatures": signatures,
        "summary": totals,
        "nested": {
            str(ratio): {str(d): all_nested(d, ratio) for d in (2, 3, 4)}
            for ratio in (F(7, 5), F(4, 3))
        },
        "pairs": entries,
    }


def source_moments(r1, r2, s1, s2):
    assert 0 < r1 < r2
    energy = (r2 * s2 - r1 * s1) / (pi * (r2**2 - r1**2))
    return energy, r1**2 * energy - r1 * s1 / pi


if __name__ == "__main__":
    data = screen()
    (HERE / "records.json").write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps({k: data[k] for k in ("cuts", "summary", "nested")}))
