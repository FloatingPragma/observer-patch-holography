"""Test two fixed calibrations of receipt gaps on native local words."""

import argparse
from collections import Counter
from itertools import pairwise
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BRIDGE = runpy.run_path(str(HERE.parent / "read.py"))
GRAVITY = BRIDGE["READER"]
HOMES = (13, 26)
# Columns are start receipt door, outgoing door, end receipt door in base 3,
# using each site's printed incoming and outgoing port numbers.
FIRST_HALF = {
    13: [9,3,1,12,3,3,1,3,2,7,1,5,1,1,1,9,1,1,9,1,1,5,1,1,9,1,1],
    26: [1,2,1,1,4,7,5,1,8,1,1,1,2,1,1,2,1,1,3,3,1,1,1,1,5,1,1],
}
ALL_RELEASES = {
    13: [16,6,8,16,6,4,19,8,3,18,1,11,1,1,2,15,1,1,16,1,1,5,1,1,15,3,1],
    26: [1,2,3,2,6,6,10,1,15,1,1,1,4,1,5,2,1,8,6,4,1,14,1,1,18,1,1],
}
# A second witness calibrated jointly to placements 10 and 11. Entries use
# tenths of the earlier fitting unit, so the certificate has integer entries.
JOINT = {
    13: [245,93,146,175,49,40,185,30,63,228,10,202,10,10,20,178,10,10,206,10,10,89,10,10,159,39,10],
    26: [10,20,160,20,20,60,89,10,159,10,10,10,66,10,59,29,10,136,86,73,10,10,10,10,228,10,10],
}

# (placement, release, earlier site and credit, later site and credit, weight)
CROSSINGS = [
    (6, 15, 13, 1935, 26, 1917, 2), (6, 27, 26, 1947, 13, 1959, 2),
    (8, 15, 26, 1916, 13, 1936, 2), (8, 16, 13, 1939, 26, 1920, 2),
    (10, 15, 26, 1913, 13, 1933, 1), (10, 31, 13, 1963, 26, 1952, 1),
    (11, 15, 26, 1913, 13, 1933, 3), (11, 15, 13, 1933, 26, 1914, 4),
    (11, 40, 26, 1974, 13, 1981, 1),
    (12, 51, 26, 1998, 13, 1997, 5), (12, 57, 13, 2010, 26, 2012, 5),
]


def notebooks(opening, flights):
    sites = GRAVITY["site_books"](1503, opening)
    reader = GRAVITY["Reader"](sites)
    visits = []
    for grant, raw in enumerate(flights, 1):
        _, legs = reader.read(raw, 47)
        visits.extend((grant, receipt[0], receipt[2]) for _, _, receipt in legs
                      if receipt and receipt[0] in HOMES)
    gaps = {}
    for home in HOMES:
        local = b"".join(bytes.fromhex(raw.get(str(home), "")) for raw in flights)
        incoming = [i for i, word in enumerate(local) if (word & 7) >= 3]
        first = sites[home]["credit"] + 1
        assert [c for _, h, c in visits if h == home] == list(range(first, first + len(incoming)))
        windows = []
        for start, end in pairwise(incoming):
            assert end == start + 2
            a, middle, b = [word & 7 for word in local[start:end+1]]
            assert 3 <= a < 6 and 0 <= middle < 3 and 3 <= b < 6
            windows.append(9 * (a - 3) + 3 * middle + b - 3)
        gaps[home] = (first, windows)
    return visits, gaps


def ticks(gaps, table, origin26):
    result = {}
    for home, (first, windows) in gaps.items():
        date = origin26 if home == 26 else 0
        result[home, first] = date
        for credit, key in enumerate(windows, first + 1):
            duration = table[home][key]
            assert duration > 0
            date += duration
            result[home, credit] = date
    return result


def comparisons(visits, dates):
    for (previous, home, credit), (grant, peer, incoming) in pairwise(visits):
        if home != peer:
            yield grant, previous == grant, peer, dates[peer,incoming] - dates[home,credit]


def clock_origin_bounds(visits, gaps, table):
    # Set the first receipt at 13 to zero. Let the date of 26's first receipt
    # float. A switch to 26 gives a strict lower bound; a switch to 13 an upper.
    readings = comparisons(visits, ticks(gaps, table, 0))
    lower, upper = [], []
    for grant, same_release, receiver, delta in readings:
        if same_release and receiver == 26:
            lower.append((-delta, grant))
        if same_release and receiver == 13:
            upper.append((delta, grant))
    return max(lower), min(upper)


def refit(visits, gaps):
    """Optional minimum-sum fit using only the supplied training prefix."""
    from scipy.optimize import linprog

    vectors = {}
    for home, (first, keys) in gaps.items():
        counts = [0] * 55
        counts[0] = int(home == 26)
        base = 1 + 27 * HOMES.index(home)
        vectors[home, first] = counts.copy()
        for credit, key in enumerate(keys, first + 1):
            counts[base + key] += 1
            vectors[home, credit] = counts.copy()
    rows = []
    for (_, h, c), (_, k, d) in pairwise(visits):
        if h != k:
            rows.append([x - y for x, y in zip(vectors[h,c], vectors[k,d])])
    fit = linprog([0] + [1] * 54, A_ub=rows, b_ub=[-1] * len(rows),
                  bounds=[(None, None)] + [(1, None)] * 54, method="highs")
    assert fit.success
    return fit.fun


def certify_obstruction(panels, archive):
    """Sum nonnegative causal time differences as formal linear expressions."""
    total = Counter()
    for placement, grant, home, before, peer, after, weight in CROSSINGS:
        visits, gaps = panels[placement]
        assert ((grant, home, before), (grant, peer, after)) in pairwise(visits)
        # The complete compact words at these two sites have the same payload
        # for every receipt and every intervening payment in these histories.
        words = archive[f"1503/{placement}"]["flights"]
        assert all(word >> 3 == 31 for raw in words for h in HOMES
                   for word in bytes.fromhex(raw.get(str(h), "")))
        for h, c, sign in ((home, before, -1), (peer, after, 1)):
            first, keys = gaps[h]
            total["origin", placement, h] += sign * weight
            for key, count in Counter(keys[:c-first]).items():
                total["duration", h, key] += sign * weight * count
    # Index 14 is the three-word interval fc f9 fd at 13. If every compared
    # later date is at least its earlier date, this duration must be ≤ 0.
    assert {k: v for k, v in total.items() if v} == {("duration", 13, 14): -5}


def verify(check_fit=False):
    archive = GRAVITY["load"](BRIDGE["FREE"] / "held-books.json.gz")
    flights = archive["1503/11"]["flights"]
    visits, gaps = notebooks(11, flights)
    assert len(visits) == 249
    for stop, table, origin in ((32, FIRST_HALF, -10), (64, ALL_RELEASES, -18)):
        checks = list(comparisons(visits, ticks(gaps, table, origin)))
        training = [dt for grant, _, _, dt in checks if grant <= stop]
        assert min(training) >= 1
        if stop == 32:
            held = [dt for grant, same, _, dt in checks if grant > stop and same]
            assert Counter((dt > 0) - (dt < 0) for dt in held) == {1: 34, 0: 1, -1: 20}
        else:
            assert len(training) == 133 and sum(same for _, same, _, _ in checks) == 110
        if check_fit:
            prefix, prefix_gaps = notebooks(11, flights[:stop])
            # The frozen tables provide integer feasibility certificates. The
            # optional optimizer checks their objective on the training set.
            assert abs(refit(prefix, prefix_gaps) - sum(map(sum, table.values()))) < 1e-7
    other = notebooks(10, archive["1503/10"]["flights"])
    low, high = clock_origin_bounds(*other, ALL_RELEASES)
    assert len(other[0]) == 249 and low == (-12, 57) and high == (-17, 7)
    print("Opening 11: half-fit gets 34/55 held causal changes right, 1 tie, 20 reversed.")
    print("Full fit: 249 receipts with 110/110 within-release changes in causal order.")
    print("Opening 10, frozen full fit:", len(other[0]), "receipts;",
          "26's required origin is above", low, "and below", high, "(value, grant).")
    for v, g in ((visits, gaps), other):
        assert min(dt for _, _, _, dt in comparisons(v, ticks(g, JOINT, -208))) >= 10
    compatible = []
    panels = {10: other, 11: (visits, gaps)}
    for placement in range(16):
        if placement in (10, 11):
            continue
        panel = notebooks(placement, archive[f"1503/{placement}"]["flights"])
        panels[placement] = panel
        lower, upper = clock_origin_bounds(*panel, JOINT)
        if lower[0] < upper[0]:
            compatible.append(placement)
    assert not compatible
    certify_obstruction(panels, archive)
    print("Joint fit passes both calibration placements. Additional placements",
          "permitting some clock origin for all within-release comparisons:", compatible)
    print("Eleven weighted causal differences equal minus five durations of fc f9 fd at 13.")
    return low, high


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true", help="check training optima using SciPy")
    verify(parser.parse_args().refit)
