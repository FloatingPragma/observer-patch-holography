"""Locate an anonymous work buyer among the stations with signed contacts."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "clock.py"))
LENGTH = run_path(str(HERE / "held" / "forecast.py"))["length"]
ISSUED = bytes(int(i % 8 < 3) for i in range(256))


def issues(words):
    return bytes.fromhex(words).translate(ISSUED).count(b"\x01")


def readings(row):
    *known, buyer = map(str, row["members"])
    for dose, columns in row["columns"].items():
        # In each pair the two blank subtractions at each receiving home
        # cancel. Only the signed issues of the two named buyers enter.
        sq = []
        for h in known:
            raw = (
                issues(columns[h][h])
                + issues(columns[buyer][buyer])
                - issues(columns[h][buyer])
                - issues(columns[buyer][h])
            )
            sq.append(Fraction(raw, 3 * int(dose)))
        yield tuple(sqrt(x) for x in sq)


def compatible(measured, predictions, anchors):
    return tuple(
        site
        for site, values in predictions.items()
        if all(abs(measured[i] - values[i]) <= 0.025 * values[i] for i in anchors)
    )


def main():
    contacts = set()
    panels = set()
    for _, homes, _, signed, _ in CLOCK["trials"]():
        panels.add(homes)
        contacts.update(tuple(sorted((a[0], b[0]))) for a, b in signed.items())
    (homes,) = panels
    frame = CLOCK["REALIZE"](contacts, homes[:4])
    predictions = {u: [LENGTH(v, frame[h]) for h in homes] for u, v in frame.items()}
    assert len(predictions) == 26
    archive = CLOCK["ECHO"]["load"](HERE / "held" / "six-21.json.gz")
    complete, single = Counter(), Counter()
    correct = 0
    all_anchors = tuple(range(5))
    subsets = {a for n in range(1, 6) for a in combinations(all_anchors, n)}
    for row in archive.values():
        assert tuple(row["members"][:5]) == homes
        for obs in readings(row):
            found = compatible(obs, predictions, all_anchors)
            complete[found] += 1
            single[compatible(obs, predictions, (0,))] += 1
            target = (row["members"][-1],)
            correct += found == target
            subsets = {a for a in subsets if compatible(obs, predictions, a) == target}
    print(
        "Five anchors:",
        [(tuple(u % 1000 for u in sites), n) for sites, n in complete.items()],
    )
    print(
        "One anchor:",
        [(tuple(sorted(u % 1000 for u in sites)), n) for sites, n in single.items()],
    )
    assert sum(complete.values()) == correct == 64 and all(len(s) == 6 for s in single)
    minimum = min(map(len, subsets))
    print(
        "Smallest sufficient subsets across all 64 readings:",
        ["".join("YFOPK"[i] for i in s) for s in sorted(subsets) if len(s) == minimum],
    )
    print(correct, "of", sum(complete.values()), "identifications unique and correct")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
