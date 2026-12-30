"""Acquire separate free flights and independently purchased ranges after the response."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parent / "live.py"))
LIVE, CLOCK, N = (RADAR[k] for k in ("LIVE", "CLOCK", "N"))
SOURCE = HERE.parents[5]
READER = run_path(str(SOURCE / "read.py"))


def acquire():
    chart, panel, blank, banks = CLOCK["specimens"](2)
    d = panel[2]
    source = LIVE["load"](SOURCE / "late.json.gz")["2"]
    sink = source["sink"]
    buy = LIVE["purchase"]
    pages = LIVE["pages"]
    direct = banks["direct"][2]
    after_blank = buy(blank, {268: 1})
    after_direct = buy(direct, {268: 1})
    after_late = buy(after_blank, {d: 1})
    b = pages(blank, after_blank, chart)
    f = pages(direct, after_direct, chart)
    assert b == source["formation"] and f == source["probes"]["268"][0]
    path, _ = READER["flight"](f, 268, chart, sink)
    tail = path[860:]
    assert len(tail) == 11 and tail[0] == (276, 2, 283)
    late = pages(after_blank, after_late, chart)
    assert all(
        b.get(str(h), "") + late.get(str(h), "") == f.get(str(h), "") for h in chart
    )
    launchers = sorted({258, 440, *[h for h, _, _ in tail]})
    depth = READER["distances"](chart, [d])
    first_by_depth = {}
    for h, _, _ in tail:
        if h != d:
            first_by_depth.setdefault(depth[h], h)
    ranged = sorted({258, 440, *first_by_depth.values()})
    arms = {"caught": after_blank, "direct": after_direct, "delayed": after_late}
    cases = {}
    for key, old in arms.items():
        books = {}
        for h in launchers:
            fresh = buy(old, {h: 1})
            books[h] = pages(old, fresh, chart)
        sites = {d, *ranged}
        for h in ranged:
            flight, _ = READER["flight"](books[h], h, chart, sink)
            sites.update(v for _, _, v in flight[:2] if v != sink)
        if key == "delayed":
            assert books == cases["direct"]["flights"]
            range_books = {}
        else:
            watched = set(sites) | {
                v
                for h in sites
                for v in list(chart[h][0]) + list(chart[h][1])
                if v in chart
            }
            range_books = {"zero": {}}
            for h in sorted(sites):
                for dose in (48, 96):
                    z = buy(old, {h: dose})
                    range_books[f"{h}/{dose}"] = pages(old, z, watched)
        clock_homes = set(launchers)
        cases[key] = dict(
            flights=books,
            range_books=range_books,
            sites=sorted(sites),
            clocks={h: [int(old.debit[h]), int(old.credit[h])] for h in clock_homes},
            bid=CLOCK["bid"](old, d),
        )
        print(key, len(books), len(sites), flush=True)
    return dict(ranged=ranged, delayed=late, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the archive.")
    CLOCK["LAB"]["archive"](HERE / "books.json.gz", acquire(), bool(sys.argv[1:]))
