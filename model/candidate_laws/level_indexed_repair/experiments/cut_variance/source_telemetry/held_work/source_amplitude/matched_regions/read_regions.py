"""Find four-preparation exchanges with matched regional journal populations."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from disjoint_cuts import A, B, CUT, book, boundary, counts, load


def inventory(region, words):
    homes = sorted(region)
    return [tuple(row.get(h, b"") for h in homes) for row in words]


def exposure_rank(views):
    """Rank of the map from the 16 exposures to the three record histograms."""
    pivots = {}
    for view in views:
        for label in set(view):
            row = [Fraction(x == label) for x in view]
            for j, value in enumerate(row):
                if not value:
                    continue
                if j not in pivots:
                    pivots[j] = [v / value for v in row]
                    break
                basis = pivots[j]
                for i in range(j, 16):
                    row[i] -= value * basis[i]
    return len(pivots)


def balanced_exchanges(views, sign):
    """Each equal two-arm mixture must match each supplied marginal separately."""
    groups = defaultdict(list)
    for a, b in combinations(range(16), 2):
        if sign[a] == sign[b]:
            key = tuple(tuple(sorted((view[a], view[b]))) for view in views)
            groups[key].append((a, b))
    return sorted(
        (plus, minus)
        for pairs in groups.values()
        for plus in pairs
        if sign[plus[0]] == 1
        for minus in pairs
        if sign[minus[0]] == -1
    )


def focal_classes(fine, coarse, arm):
    """All possible classes of this arm after any count-preserving local readout."""
    certain = {m for m in range(16) if fine[m] == fine[arm]}
    optional = {}
    for m in range(16):
        if coarse[m] == coarse[arm] and m not in certain:
            optional.setdefault(fine[m], set()).add(m)
    return [
        certain.union(*selected)
        for k in range(len(optional) + 1)
        for selected in combinations(optional.values(), k)
    ]


def cross_ratios(x, y, a_words, b_words, exchange):
    # The four arms form a full 2 x 2 table. At each of the two X values there
    # is one focal A book; analogously for Y. Selections at unequal counts are
    # independent and always extend to a partition, leaving all other books apart.
    plus, minus = exchange
    arms = plus + minus
    axes = []
    for counts_on_axis, fine in ((x, a_words), (y, b_words)):
        coordinates = sorted({counts_on_axis[m] for m in arms})
        assert len(coordinates) == 2
        assert all(
            len({fine[m] for m in arms if counts_on_axis[m] == c}) == 1
            for c in coordinates
        )
        axes.append(coordinates)
    assert len({(x[m], y[m]) for m in arms}) == 4
    options = [
        focal_classes(fine, coarse, next(m for m in arms if coarse[m] == value))
        for coarse, fine, coords in ((x, a_words, axes[0]), (y, b_words, axes[1]))
        for value in coords
    ]
    ratios = set()
    choices = 0
    for regions in product(*options):
        sizes = [
            len(regions[axes[0].index(x[m])] & regions[2 + axes[1].index(y[m])])
            for m in arms
        ]
        ratios.add(Fraction(sizes[0] * sizes[1], sizes[2] * sizes[3]))
        choices += 1
    return dict(
        localSelections=choices, multiplicityRatios=[str(r) for r in sorted(ratios)]
    )


def survey(seed):
    directory = CUT / "nested_sources" if seed == 1501 else CUT
    archived = load(directory / f"books-202-{seed}.json.gz")
    sites = {int(h): row for h, row in archived["sites"].items()}
    sink = archived["sink"]
    words, data = [], []
    cuts = [boundary(region, sites) for region in (A, B, A | B)]
    for m in range(16):
        run = archived["modes"]["location"]["runs"][str(m)]
        grants = [p[bool(m & (1 << i))] for i, p in enumerate(archived["sourcePairs"])]
        paid = counts(run, sites, grants, sink)
        row = [
            sum(paid.get(inside, 0) - paid.get(outside, 0) for inside, outside in cut)
            for cut in cuts
        ]
        assert row[2] == row[0] + row[1]
        words.append(book(run["words"]))
        data.append(row)
    x, y, total = zip(*data, strict=True)
    sign = [(-1) ** z for z in total]
    a, b = inventory(A, words), inventory(B, words)
    assert len(set(zip(a, b))) == 16
    assert all(len({x[m] for m in range(16) if a[m] == row}) == 1 for row in set(a))
    assert all(len({y[m] for m in range(16) if b[m] == row}) == 1 for row in set(b))
    ring = {15, 30}
    by_depth = []
    for k in range(7):
        view = inventory(ring, words)
        valid = balanced_exchanges([a, b, view], sign)
        by_depth.append(
            dict(
                depth=k,
                homes=len(ring),
                jointClasses=len(set(view)),
                unresolvedDirections=16 - exposure_rank((a, b, view)),
                exchanges=valid,
            )
        )
        ring |= {v for h in ring for v in sites[h]["near"] if v != sink}
    result = dict(regionalClasses=[len(set(a)), len(set(b))], rings=by_depth)
    if seed == 1499:
        assert len(set(b)) == 16 and not by_depth[0]["exchanges"]
        return result
    chosen = ((6, 15), (7, 14)) if seed == 1500 else ((0, 9), (1, 8))
    last = max(d["depth"] for d in by_depth if chosen in d["exchanges"])
    assert last == {1500: 3, 1501: 5}[seed]
    assert (
        not by_depth[last + 1]["exchanges"]
        and by_depth[last + 1]["unresolvedDirections"] == 0
    )
    # Closed junction books all coincide on the four focal arms at depth zero.
    assert len({inventory({15, 30}, words)[m] for side in chosen for m in side}) == 1
    # The two regions do preserve their own complete words, individually, in law.
    for fine in (a, b):
        assert Counter(fine[m] for m in chosen[0]) == Counter(
            fine[m] for m in chosen[1]
        )
    if seed == 1501:
        # Positive control: two previously unread journal lengths separate the
        # exposures jointly; neither station's histogram separates them alone.
        pairs = {
            m: [len(words[m].get(h, b"")) for h in (1, 3)]
            for group in chosen
            for m in group
        }
        assert [pairs[m] for m in chosen[0] + chosen[1]] == [
            [8, 6],
            [9, 5],
            [8, 5],
            [9, 6],
        ]
        result["additionalReading"] = dict(homes=[1, 3], suffixLengths=pairs)
    coarse = Counter(zip(x, y))
    sizes = [coarse[x[m], y[m]] for pair in chosen for m in pair]
    assert sorted(sizes[:2]) == [1, 4] and sizes[2:] == [2, 2]
    assert sizes[0] * sizes[1] == sizes[2] * sizes[3]  # count-only entropy slope
    assert len(set(zip(a, b))) == 16  # full joint cells are singletons
    movement = cross_ratios(x, y, a, b, chosen)
    assert (
        movement["multiplicityRatios"][0] == "1/4"
        and movement["multiplicityRatios"][-1] == "4"
    )
    result.update(
        chosen=chosen,
        matchedThrough=last,
        countsByArm={str(m): data[m] for side in chosen for m in side},
        **movement,
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    result = {str(seed): survey(seed) for seed in (1499, 1500, 1501)}
    path = HERE / "readings.json"
    encoded = json.dumps(result, indent=2) + "\n"
    if args.record:
        path.write_text(encoded)
    else:
        assert path.read_text() == encoded
    for seed, r in result.items():
        print(
            seed,
            r["regionalClasses"],
            r.get("chosen"),
            r.get("matchedThrough"),
            r.get("localSelections"),
            r.get("multiplicityRatios"),
        )
