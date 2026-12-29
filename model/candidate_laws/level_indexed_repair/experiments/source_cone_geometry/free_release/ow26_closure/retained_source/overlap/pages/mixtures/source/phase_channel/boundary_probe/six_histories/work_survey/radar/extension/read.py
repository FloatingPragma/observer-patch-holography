"""Find the first one-receipt echo in each ordered pair's 192 launches."""

from collections import Counter
from itertools import permutations
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parent / "read.py"))
load = RADAR["load"]


def first_echo(anchor, target, path):
    """Count only issuing-station receipts through its first return after the target."""
    if target not in path[1:]:
        return None
    hit = path.index(target, 1)
    if anchor not in path[hit + 1 :]:
        return None
    end = path.index(anchor, hit + 1)
    return path[1 : end + 1].count(anchor)


def compare(width, date, stations, init, end, roster):
    hits, one, totals = {}, {}, {}
    for i, anchor in enumerate(stations):
        start = init["start"]
        shots = [s["query"] for s in init["drivers"][i]] + end[i]
        for shot, record in enumerate(shots, 1):
            path = RADAR["check_ray"](anchor, start, record, stations, roster)
            for j, target in enumerate(stations):
                if i == j:
                    continue
                elapsed = first_echo(anchor, target, path)
                if elapsed is not None:
                    assert elapsed >= 1
                    if elapsed == 1:
                        one.setdefault((i, j), shot)
                    if shot <= 24:
                        hits[i, j] = min(hits.get((i, j), elapsed), elapsed)
                    totals.setdefault((i, j), Counter())[elapsed] += 1
            start = record["clocks"]
    pairs = list(permutations(range(4), 2))
    misses = [(i, j, hits[i, j], one.get((i, j))) for i, j in pairs if hits[i, j] != 1]
    for i, j, minimum, first in misses:
        assert min(i, j) > 0 and minimum > 1
        assert all(hits[edge] == 1 for edge in [(j, i), (0, i), (i, 0), (0, j), (j, 0)])
        assert first is None or first > 24
    home = set(one)
    measured = sum(sum(totals[p].values()) for p in pairs)
    fast = sum(totals[p][1] for p in pairs)
    print(
        width,
        date,
        "above one then first one:",
        misses,
        "four all by",
        max(one[p] for p in pairs) if set(pairs) <= home else None,
        "five all by",
        max(one.values()) if len(home) == 20 else None,
        "longer echoes",
        measured - fast,
        "of",
        measured,
    )
    expected = {
        ("3", (1, 1)): (25, 34),
        ("3", (1, 2)): (39, 39),
        ("5", (1, 1)): (34, 36),
        ("5", (1, 2)): (15, 29),
    }
    assert (
        len(home) == 20
        and (max(one[p] for p in pairs), max(one.values())) == expected[width, date]
    )
    return (misses, len(home), sorted((p, dict(c)) for p, c in totals.items()))


def endpoint_bound(stations, roster, book):
    work = RADAR["WORK"]
    counts = {
        int(h): work["compare_books"](words, book["local"], roster, stations)
        for h, words in book["columns"]["96"].items()
    }

    def distance(i, j):
        a, b = stations[i], stations[j]
        squared = Fraction(
            counts[a][a] + counts[b][b] - counts[a][b] - counts[b][a], 288
        )
        return work["sqrt_enclosure"](squared)

    def bound(i, j, k, last):
        sums = [
            distance(i, j) + distance(k, last),
            distance(i, k) + distance(j, last),
            distance(i, last) + distance(j, k),
        ]
        lower = (max(s.lo for s in sums) - min(s.hi for s in sums)) / 4
        upper = (max(s.hi for s in sums) - min(s.lo for s in sums)) / 4
        assert lower > 0 and upper - lower < Fraction(1, 10**15)
        return (lower + upper) / 2

    w_error, z_error = bound(0, 1, 2, 3), bound(0, 1, 2, 4)
    assert z_error > Fraction(63, 1000)
    print(
        "  stationary endpoint correction: at least",
        f"{float(w_error):.8f} (W quartet), {float(z_error):.8f} (Z quartet) work length",
    )
    return w_error, z_error


def main():
    old = load(HERE.parent / "books.json.gz")
    archive = load(HERE / "books.json.gz")
    prices = load(HERE.parents[1] / "books.json.gz")
    for width, r in archive.items():
        orig = old[width]
        assert set(orig["settings"]) == set(r["settings"])
        assert set(r["rows"]) == set(r["settings"].values())
        seen, settings = {}, {}
        for name, key in r["settings"].items():
            parent = orig["settings"][name]
            date = RADAR["WORK"]["SIX"]["sums"](name.split("/"))
            jp = (parent, key)
            if jp not in seen:
                assert all(len(arm) == 168 for arm in r["rows"][key])
                seen[jp] = compare(
                    width,
                    date,
                    orig["landmarks"],
                    orig["rows"][parent],
                    r["rows"][key],
                    r["roster"],
                )
            if date in settings:
                assert settings[date] == seen[jp]
            if date not in settings:
                endpoint_bound(
                    orig["landmarks"],
                    prices[width]["roster"],
                    prices[width]["cases"][name]["ordinary"]["book"],
                )
            settings[date] = seen[jp]
        assert len(settings) == 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
