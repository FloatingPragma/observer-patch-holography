"""Range inequalities for one four-observer region, read on two receipt clocks."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
FREE = HERE.parents[1]
lab = run_path(str(FREE / "read.py"))
FACE = (13, 47, 51)
MENUS = {"singleApex": (15,), "mirrorPair": (9, 11)}


def inspect(raw, seed, placement):
    sites = lab["site_books"](seed, placement)
    reader = lab["Reader"](sites)
    shortest = {name: {} for name in MENUS}
    windows = {name: defaultdict(int) for name in MENUS}
    for grant, flight in enumerate(raw["flights"], 1):
        path, tickets = reader.read(flight, 47)
        for name, apices in MENUS.items():
            enrolled = {*FACE, *apices}
            order = [i for i, site in enumerate(path) if site in enrolled]
            for left, first in enumerate(order):
                clock = path[first]
                if clock not in (47, *apices):
                    continue
                base_legs = apex_legs = axial_legs = 0
                for i, j in pairwise(order[left:]):
                    a, b = path[i], path[j]
                    if a != b:
                        if a in apices and b in apices:
                            axial_legs += 1
                        elif a in apices or b in apices:
                            apex_legs += 1
                        else:
                            base_legs += 1
                    if b != clock or not (base_legs or apex_legs or axial_legs):
                        continue
                    issue, receipt = tickets[first][1], tickets[j - 1][2]
                    assert issue[0] == receipt[0] == clock
                    span = receipt[2] - issue[2] + 1
                    key = (clock, base_legs, apex_legs, axial_legs)
                    windows[name][clock] += 1
                    old = shortest[name].get(key)
                    if old is None or old["span"] > span:
                        shortest[name][key] = dict(
                            clock=clock,
                            base=base_legs,
                            apex=apex_legs,
                            axial=axial_legs,
                            span=span,
                            grant=grant,
                            issue=tickets[first][0],
                            receipt=tickets[j - 1][0],
                            credits=[issue[2], receipt[2]],
                        )
    return shortest, windows


def allows(row, scale, large):
    # In units of scale the big face has side 1 and height 1/8, the
    # small face has side 1/2 and height 1/2. All three apex ranges agree.
    side = Q(1) if large else Q(1, 2)
    height = Q(1, 8) if large else Q(1, 2)
    arm2 = side**2 / 3 + height**2
    tail = row["span"] - scale * (row["base"] * side + 2 * row["axial"] * height)
    return tail >= 0 and tail**2 >= arm2 * (scale * row["apex"]) ** 2


def highest(rows, large):
    # A rational bracket for the largest allowed scale on the recorded
    # inequalities. Each row is monotone; the failed endpoint has a ticket witness.
    unit = 2**20
    lo, hi = 0, unit
    while all(allows(row, Q(hi, unit), large) for row in rows):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if all(allows(row, Q(mid, unit), large) for row in rows):
            lo = mid
        else:
            hi = mid
    witness = next(row for row in rows if not allows(row, Q(hi, unit), large))
    return dict(lower=str(Q(lo, unit)), upper=str(Q(hi, unit)), witness=witness)


def run():
    books = lab["load"](FREE / "books.json.gz") | lab["load"](
        FREE / "held-books.json.gz"
    )
    by_opening = {}
    for seed in range(1499, 1504):
        pool = {name: {} for name in MENUS}
        counts = {name: defaultdict(int) for name in MENUS}
        for m in range(16):
            local, windows = inspect(books[f"{seed}/{m}"], seed, m)
            for name in MENUS:
                for clock, n in windows[name].items():
                    counts[name][clock] += n
                for row in local[name].values():
                    tag = row["base"], row["apex"], row["axial"]
                    if tag not in pool[name] or row["span"] < pool[name][tag]["span"]:
                        pool[name][tag] = dict(placement=m, **row)
        by_opening[str(seed)] = {}
        for name in MENUS:
            # Accept both source assignments on every placement; keep the first
            # actual clock window that rules out any larger scale at this precision.
            rows = list(pool[name].values())
            by_opening[str(seed)][name] = dict(
                windows=dict(counts[name]),
                small=highest(rows, False),
                large=highest(rows, True),
            )
    common = min(
        Q(o[name][size]["lower"])
        for o in by_opening.values()
        for name in MENUS
        for size in ("small", "large")
    )
    scale = Q(1, 3)
    while scale > common:
        scale /= 2
    # V/(sqrt(3)*(cT)^3) = (side^2/4)*height/3. This agrees even
    # preparation by preparation, after reversing which sign has the large face.
    assert (scale**2 / 4) * (scale / 8) / 3 == ((scale / 2) ** 2 / 4) * (scale / 2) / 3
    return dict(
        openings=by_opening,
        commonScale=str(scale),
        volumeInSqrtThree=str(scale**3 / 96),
        heightRatio="1/4",
        areaGapInSqrtThree=str(3 * scale**2 / 16),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    output = json.dumps(run(), indent=2) + "\n"
    dest = HERE / "survey.json"
    if args.record:
        dest.write_text(output)
    assert dest.read_text() == output
    print(
        "Four-station flight windows, volume-preserving shapes and failing tickets verified."
    )
