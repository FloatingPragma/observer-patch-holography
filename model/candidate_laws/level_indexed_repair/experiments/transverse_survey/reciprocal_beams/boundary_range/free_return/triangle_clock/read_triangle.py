"""Compare nested spans and triangular itineraries on actual paired flight tickets."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from runpy import run_path
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FREE = HERE.parent
sys.path.insert(0, str(FREE))
from source_records import load, site_books  # noqa: E402

sys.path.insert(0, str(HERE))
from perimeter import perimeter_cap  # noqa: E402
from affine import add_crossings, optimal_width  # noqa: E402

Reader = run_path(str(FREE / "read.py"))["Reader"]

TRIANGLE = {13, 47, 51}
PAIRS = ((13, 47), (47, 51), (13, 51), (4, 13), (13, 26), (4, 15))
HOMES = sorted({h for pair in PAIRS for h in pair})


def triangular_counts(path, legs):
    # Each segment is bounded by two successive visits to the caller.
    start = 0
    visited = []
    completed = []
    for end, home in enumerate(path[1:], 1):
        if home not in TRIANGLE:
            continue
        if home == 47:
            sequence = [47, *visited, 47]
            edges = Counter(
                tuple(sorted((a, b))) for a, b in zip(sequence, sequence[1:]) if a != b
            )
            assert legs[end - 1][2][2] == legs[start][1][2] + 1
            completed.append(
                (tuple(edges[p] for p in ((13, 47), (47, 51), (13, 51))), start, end)
            )
            start = end
            visited = []
        elif not visited or visited[-1] != home:
            visited.append(home)
    return completed


def compact(leg):
    ticket, sent, got = leg
    return [list(ticket), list(sent), list(got)]


def measure(seed, mask, raw):
    bank = Reader(site_books(seed, mask))
    best = {}
    comparisons = {pair: ({}, {}) for pair in PAIRS}
    perimeter = Q(0)
    windows = {}
    all_returns = []
    clockwise = Counter()
    winner = None
    for n, words in enumerate(raw["flights"], 1):
        path, legs = bank.read(words, 47)
        visits = {h: [] for h in HOMES}
        for i, h in enumerate(path[:-1]):
            if h in visits:
                visits[h].append(i)
        terminal_legs = [
            leg for leg in legs if leg[1][0] in HOMES or (leg[2] and leg[2][0] in HOMES)
        ]
        for a, b in PAIRS:
            add_crossings(*comparisons[a, b], terminal_legs, a, b, n)
            for outer, inner in ((a, b), (b, a)):
                for i, start in enumerate(visits[outer]):
                    for end in visits[outer][i + 1 :]:
                        # Inner visits are actual two-ended detections followed
                        # by issues of the very same freely traveling unit.
                        inside = [v for v in visits[inner] if start < v < end]
                        if len(inside) < 3:
                            continue
                        left, right = inside[0], inside[-1]
                        outer_width = legs[end - 1][2][2] - legs[start][1][2] + 1
                        inner_floor = legs[right][1][2] - legs[left - 1][2][2] - 1
                        assert inner_floor == len(inside) - 2
                        ratio = Q(inner_floor, outer_width)
                        key = (outer, inner)
                        if key not in best or ratio > best[key][0]:
                            best[key] = (
                                ratio,
                                dict(
                                    grant=n,
                                    outer=[
                                        compact(legs[start]),
                                        compact(legs[end - 1]),
                                    ],
                                    inner=[
                                        compact(legs[left - 1]),
                                        compact(legs[right]),
                                    ],
                                    bins=[inner_floor, outer_width],
                                ),
                            )
        trips = triangular_counts(path, legs)
        all_returns.extend(
            (edges, legs[start][1][2], legs[end - 1][2][2])
            for edges, start, end in trips
        )
        for i, (_, start, _) in enumerate(trips):
            totals = [0, 0, 0]
            for j in range(i, len(trips)):
                edges, _, end = trips[j]
                totals = [total + v for total, v in zip(totals, edges, strict=True)]
                key = tuple(totals)
                span = legs[end - 1][2][2] - legs[start][1][2] + 1
                windows[key] = min(windows.get(key, span), span)
                if min(totals) == 0:
                    continue
                # Longest side cannot exceed the other two. The minimum of
                # weighted length / perimeter on this cone is half the sum
                # of the two smallest edge counts (degenerate triangle).
                lower = Q(sum(sorted(totals)[:2]), 2)
                upper = legs[end - 1][2][2] - legs[start][1][2] + 1
                assert upper == j - i + 2
                efficiency = lower / upper
                if efficiency > perimeter:
                    perimeter = efficiency
                    winner = dict(
                        grant=n,
                        edgeCounts=totals,
                        returns=j - i + 1,
                        issued=compact(legs[start]),
                        received=compact(legs[end - 1]),
                    )
        for edges, start, end in trips:
            if min(edges):
                first = next(h for h in path[start + 1 : end] if h in (13, 51))
                clockwise[first] += 1
    joined = dict(windows)
    for i, (edge, start, _) in enumerate(all_returns):
        na = nb = nc = 0
        for j in range(i, len(all_returns)):
            (a, b, c), _, end = all_returns[j]
            na += a
            nb += b
            nc += c
            span = end - start + 1
            # The caller sees no other receipt between consecutive completed
            # returns, including those on two independently admitted units.
            assert span == j - i + 2
            key = na, nb, nc
            joined[key] = min(joined.get(key, span), span)
    product = {
        f"{a}/{b}": str(best.get((a, b), (0,))[0] * best.get((b, a), (0,))[0])
        for a, b in PAIRS
    }
    return dict(
        rateProducts=product,
        jointPerimeter=perimeter_cap(windows),
        acrossGrants=perimeter_cap(joined),
        affineClocks={
            f"{a}/{b}": optimal_width(*tables) for (a, b), tables in comparisons.items()
        },
        perimeterInLightCredits=str(1 / perimeter) if perimeter else None,
        triangleFirstTarget=dict(clockwise),
        bestPerimeter=winner,
        nestedIntervals={f"{a}/{b}": v[1] for (a, b), v in sorted(best.items())},
    )


def run():
    all_words = load(FREE / "books.json.gz") | load(FREE / "held-books.json.gz")
    return {
        key: measure(*map(int, key.split("/")), arm)
        for key, arm in sorted(all_words.items())
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = run()
    raw = json.dumps(result, separators=(",", ":")).encode()
    out = HERE / "triangle-readings.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        f"Paired time windows and terminal itineraries verified on {len(result)} source preparations."
    )
