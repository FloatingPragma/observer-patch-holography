"""Jointly check time and position on every observed edge of the optical fork."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPTICS = run_path(str(HERE.parent / "matched" / "all_links.py"))
REALIZE = run_path(str(HERE / "positions.py"))["realize"]
ECHO = run_path(str(HERE.parents[1] / "read.py"))


def trials():
    base = ECHO["load"](HERE.parents[2] / "books.json.gz")
    assert base["14"] == base["18"]
    panel = base["14"]
    for guide, group in panel["trials"].items():
        for holding, case in group.items():
            _, p, y, f, o = case["members"]
            k = case["clocks"][str(o)]
            for name, trial in case["runs"].items():
                graph, _, paired, issues = ECHO["FLIGHT"]["ledger"](
                    trial, panel["roster"]
                )

                def axis(a, b):
                    return [paired[n] for n in issues[a] if paired[n][0] == b]

                axes = (axis(k, o), axis(f, y), axis(8, 15))
                yield f"{guide}/{holding}/{name}", (y, f, o, p, k), graph, paired, axes


def squared(a, b, cross=Q(1, 6)):
    difference = [x - y for x, y in zip(a, b, strict=True)]
    return (Q(2, 3) - cross) * sum(x * x for x in difference) + cross * sum(
        difference
    ) ** 2


def main():
    edges = set()
    station_sets = set()
    books = list(trials())
    for _, homes, _, signed, _ in books:
        edges.update(tuple(sorted((a[0], b[0]))) for a, b in signed.items())
        station_sets.add(homes)
    (homes,) = station_sets
    y, f, o, p, k = homes
    frame = REALIZE(edges, (y, f, o, p))
    assert len(frame) == 26 and len(edges) == 28 and len(books) == 32
    assert all(squared(frame[a], frame[b]) == Q(2, 3) for a, b in edges)
    assert all(squared(frame[a], frame[b]) == 1 for a, b in ((f, o), (f, p), (o, p)))
    # The same contacts also have a planar realization. Its only null
    # direction is (1,1,1). No two observed sites differ in this direction.
    planar = Q(-1, 3)
    assert all(sum(position) in (0, 1) for position in frame.values())
    assert len({(x - z, y - z) for x, y, z in frame.values()}) == len(frame)
    assert all(squared(frame[a], frame[b], planar) == Q(2, 3) for a, b in edges)
    assert squared(frame[f], frame[o], planar) == 2
    assert squared(frame[f], frame[o]) == 1
    shifts = (0, Q(1, 4), Q(1, 2))
    durations = (Q(1, 64), Q(1, 8))
    totals = [0, 0]
    for _, _, graph, signed, axes in books:
        instrument = OPTICS["prepare"](graph, axes)
        assert instrument[1] == signed
        totals[0] += len(graph)
        totals[1] += len(signed)
        for hop in durations:
            dates = OPTICS["check"](instrument, hop, shifts, return_dates=True)
            # Our second ledger independently verifies the spatial and causal
            # interpretation of each date returned by the time solver.
            for n, parents in graph.items():
                for prev in parents:
                    elapsed = dates[n] - dates[prev]
                    assert elapsed > 0
                    if n[0] == prev[0]:
                        continue
                    assert signed[prev] == n
                    assert elapsed == hop
                    assert squared(frame[n[0]], frame[prev[0]]) == Q(2, 3)
            for series, shift in zip(axes, shifts, strict=True):
                assert all(dates[n] == j - shift for j, n in enumerate(series, 1))
    print(
        len(books), "books,", len(frame), "contact sites,", len(edges), "optical links"
    )
    print(*totals, "journal events and paired transfers over those books")
    print("Two common travel times:", *durations, "in O pilot periods")
    print(
        "Squared chart distances to O's pilot payer:",
        [(h % 1000, str(squared(frame[h], frame[k]))) for h in (y, f, o, p)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
