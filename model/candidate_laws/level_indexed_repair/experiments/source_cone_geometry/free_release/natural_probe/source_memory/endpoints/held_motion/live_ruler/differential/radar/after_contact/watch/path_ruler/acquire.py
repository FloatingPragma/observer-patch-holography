"""Buy the work distance of each impending hop between two dated returns to 258."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
LIVE, CLOCK, N = (LAB[k] for k in ("LIVE", "CLOCK", "N"))
H = 258


def acquire():
    chart, _, _, specimens = CLOCK["specimens"](2)
    bank = LIVE["purchase"](specimens["direct"][2], {268: 1})
    old = LIVE["load"](HERE.parents[1] / "books.json.gz")["cases"]["direct"]["flights"][
        str(H)
    ]
    path, end = LAB["READER"]["flight"](old, H, chart, bank.a.sink)
    assert end == bank.a.sink and path[1] == path[13] == (293, 0, H)
    moving = N["reserve"](bank, {H: 1})
    N["advance_reserved"](moving, {H: 1}, limit=0)
    all_sites = {276, *[u for u, _, _ in path[2:14]], H}
    cases = {}
    for gate in range(1, 15):
        target = path[gate - 1][2]
        old_credit = int(moving.credit[target])
        while moving.credit[target] == old_credit:
            assert not moving.settled
            moving.advance(limit=1)
        pages = LIVE["pages"](bank, moving, chart)
        prefix, tip = LAB["READER"]["flight"](pages, H, chart, bank.a.sink)
        assert prefix == path[:gate] and tip == target
        if gate < 2:
            continue
        sites = sorted(all_sites if gate in (2, 14) else {target, path[gate][2]})
        witnesses = set(sites) | {
            v for u in sites for v in chart[u][0] + chart[u][1] if v in chart
        }
        books = LIVE["survey"](moving, sites, witnesses)
        cases[str(gate)] = dict(
            sites=sites, books=books, credits=int(moving.credit[target]), prefix=pages
        )
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    CLOCK["LAB"]["archive"](HERE / "rulers.json.gz", acquire(), bool(sys.argv[1:]))
