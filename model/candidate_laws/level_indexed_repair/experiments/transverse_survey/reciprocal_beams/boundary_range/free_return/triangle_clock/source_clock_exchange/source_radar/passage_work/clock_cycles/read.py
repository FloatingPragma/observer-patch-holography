"""Read reciprocal clock windows from bilateral tickets on each free release."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[4]
LAB = run_path(str(FREE / "read.py"))
PAIRS = ((47, 13), (13, 47), (26, 13), (13, 26))


def reciprocal_windows(legs, outer, inner):
    previous = None
    inside = []
    for ticket, _, receipt in legs:
        if receipt is None:
            continue
        h, _, date = receipt
        event = [h, date, list(ticket)]
        if h == outer:
            if previous is not None:
                assert previous[1] + 1 == date
                assert all(a[1] + 1 == b[1] for a, b in pairwise(inside))
                yield [previous, event], inside
            previous = event
            inside = []
        elif h == inner:
            inside.append(event)


def compatible_ranges(legs):
    """Two fixed-position, bounded-speed models of the grant's exact event order."""
    homes = sorted(
        {issue[0] for _, issue, _ in legs}
        | {receipt[0] for _, _, receipt in legs if receipt}
    )
    # Leave distinct coordinates available for all the other encountered sites.
    x = {h: Fraction(i + 1, 8 * len(homes)) for i, h in enumerate(homes)}
    x[47] = 0
    dates = {}
    for i, (_, _, receipt) in enumerate(legs):
        if receipt:
            dates[receipt[0], receipt[2]] = 2 * i + 1
    spans = {
        str(h): [dates[h, end] - dates[h, start] for start, end in intervals]
        for h, intervals in (
            (47, [(1906, 1908), (1908, 1909)]),
            (13, [(1973, 1974), (1974, 1976)]),
        )
    }
    L, D = spans["47"]
    A, B = spans["13"]
    k = Fraction(B, A)
    bound = (D - k * L) / (2 * (1 + k))
    for radius in (Fraction(1, 4), Fraction(3, 4)):
        x[13] = radius
        assert len(set(x.values())) == len(homes)
        # Each leg gets one time unit from issue to receipt. The following
        # issue occurs one unit later. The last escape supplies no peer receipt.
        assert all(
            abs(x[issue[0]] - x[receipt[0]]) <= 1
            for _, issue, receipt in legs
            if receipt
        )
        assert radius <= bound
    return dict(
        clockSpans=spans,
        ratio=str(k),
        bound=str(bound),
        allowedSeparations=["1/4", "3/4"],
    )


def read():
    runs = LAB["load"](FREE / "held-books.json.gz")
    focal = {}
    controls = None
    placements = {}
    for mask in range(16):
        reader = LAB["Reader"](LAB["site_books"](1503, mask))
        counts = {pair: Counter() for pair in PAIRS}
        reserved = {pair: set() for pair in PAIRS}
        flights = runs[f"1503/{mask}"]["flights"]
        assert len(flights) == 64
        for grant, words in enumerate(flights, 1):
            _, legs = reader.read(words, 47)
            if (mask, grant) == (11, 36):
                controls = compatible_ranges(legs)
            for outer, inner in PAIRS:
                pair = outer, inner
                for endpoints, contents in reciprocal_windows(legs, outer, inner):
                    counts[pair]["gaps"] += 1
                    if len(contents) < 3:
                        continue
                    counts[pair]["double"] += 1
                    # One outer gap plus the first two inner gaps. Distinct
                    # gaps may share an endpoint. A new admission starts a new flight.
                    selected = {
                        (outer, endpoints[0][1]),
                        (inner, contents[0][1]),
                        (inner, contents[1][1]),
                    }
                    assert len(selected) == 3 and reserved[pair].isdisjoint(selected)
                    reserved[pair].update(selected)
                    wanted = (
                        outer == 13
                        and endpoints[0][1] == 1973
                        or outer == 26
                        and endpoints[0][1] == 1966
                        or outer == 47
                        and endpoints[0][1] == 1908
                    )
                    if mask == 11 and grant == 36 and wanted:
                        assert len(contents) == 3
                        focal[f"{outer}/{inner}"] = dict(
                            outer=endpoints, inner=contents
                        )
        placements[str(mask)] = {f"{a}/{b}": dict(counts[a, b]) for a, b in PAIRS}
    assert len(focal) == 4
    for home in (26, 47):
        late = focal[f"{home}/13"]
        early = focal[f"13/{home}"]
        assert late["inner"][0] == early["outer"][-1]
        assert early["inner"][-1] == late["outer"][0]
    late = focal["26/13"]
    assert late["inner"][0][2] == [26, 2, 657]
    assert late["outer"][1][2] == [13, 0, 660]
    bounds = {
        f"{h}/13": [
            min(row[f"{h}/13"]["double"], row[f"13/{h}"]["double"])
            for row in placements.values()
        ]
        for h in (26, 47)
    }
    assert controls is not None
    return dict(
        grant36=focal,
        placements=placements,
        disjointLowerBounds=bounds,
        calibrationControl=controls,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    readings = read()
    saved = HERE / "readings.json"
    encoded = json.dumps(readings, sort_keys=True, indent=2) + "\n"
    if args.record:
        saved.write_text(encoded)
    assert saved.read_text() == encoded
    print("1503/11", readings["placements"]["11"])
    print(
        "Minimum disjoint violations at each placement:",
        readings["disjointLowerBounds"],
    )
