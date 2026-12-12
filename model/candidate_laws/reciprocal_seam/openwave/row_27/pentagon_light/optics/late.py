"""Distribute the first unmatched arrival by incoming side on both charts."""

from collections import Counter
from fractions import Fraction as Q

from ..atlas import direction, require
from .field import UNIT


def walks(s, ring, rec):
    """Count walks, including backtracks, by final seam and signed winding."""
    a, b = rec["source"], rec["receiver"]
    addr = {i: (r, j) for r, row in enumerate(ring) for j, i in enumerate(row)}
    f = len(ring[1])
    order = sorted(rec["pickups"][1:], key=addr.get)
    states = Counter({(a, 0): 1})
    records = []
    for n in range(1, 9):
        routes = Counter()
        after = Counter()
        for (x, w), number in states.items():
            r, i = addr[x]
            for y in s.dual[x]:
                if y not in addr:
                    continue
                t, j = addr[y]
                delta = 2 * (i * t - j * r)
                v = (
                    None
                    if w is None or t == 0
                    else w + int(delta > f * r * t) - int(delta < -f * r * t)
                )
                after[y, v] += number
                if y == b:
                    routes[x, v] += number
        if routes:
            require(
                n >= 6 and all(v in (0, -1, None) for x, v in routes),
                "Unexpected winding",
            )
            records.append([[routes[x, v] for x in order] for v in (0, -1, None)])
        states = after
    return records


def compare(s, rings, book):
    cone, ref = [walks(s, r, b) for r, b in zip(rings, book, strict=True)]
    require(len(cone) == len(ref) == 3 and cone[:2] == ref[:2], "Different early walks")
    direct, odd, central = cone[-1]
    reg, reg_odd, reg_central = ref[-1]
    require(
        direct == reg and central == reg_central and not any(reg_odd),
        "Reference routes",
    )
    require(
        not any(sum(row[1]) + sum(row[2]) for row in cone[:2]), "Earlier pole visit"
    )
    odd_weight = Q(6, len(rings[0][1])) - Q(6, len(rings[1][1]))
    delta = [Q(x) + odd_weight * y for x, y in zip(odd, central, strict=True)]

    def aligned(h):
        order = sorted(range(6), key=h["sector_ids"].__getitem__)
        return [[row[k] for k in order] for row in h["side_samples"]]

    co, fl = book
    cs, fs = map(aligned, book)
    require(cs[:7] == fs[:7], "Changed early electric samples")
    diff = [x - y for x, y in zip(cs[7], fs[7], strict=True)]
    for expected, meter in zip(delta, diff, strict=True):
        require(abs(expected * UNIT / 9**7 - meter) <= 1, "Unaccounted sector signal")
    require(
        all(co["sample"][str(i)][0] == fl["sample"][str(i)][0] for i in (5, 6, 7)),
        "Early magnetic contrast",
    )
    excess = co["sample"]["8"][0] - fl["sample"]["8"][0]
    expected = 3 * sum(delta) / 9**8
    require(abs(expected * UNIT - excess) <= 1, "Unaccounted magnetic signal")
    back = [diff[sorted(co["sector_ids"]).index(v)] for v in co["sector_ids"]]
    signed = (
        direction(back) - direction(co["central_marker"]["sides"]) + 180
    ) % 360 - 180
    return dict(
        side_order=sorted(co["sector_ids"]),
        first_unmatched=8,
        common_six=cone[0][0],
        common_seven=cone[1][0],
        common_eight=direct,
        other_way=odd,
        through_centres=central,
        extra_area_factor=str(odd_weight),
        predicted_side_units=list(map(str, delta)),
        observed_side_counts=diff,
        observed_opening=round(signed, 6),
        predicted_magnetic=str(expected),
        observed_magnetic_counts=excess,
    )
