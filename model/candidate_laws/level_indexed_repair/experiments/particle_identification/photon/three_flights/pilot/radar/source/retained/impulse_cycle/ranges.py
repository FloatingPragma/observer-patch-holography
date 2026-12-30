"""Price the two source ranges and the reversing bond on each actual arrival cut."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
S = run_path(str(HERE / "survey.py"))
LAB = S["LAB"]
ENDS = (1940, 160, 1603, 1947, 417, 1601)


def acquire(width):
    all_flights = R["load"](HERE / "lead.json.gz")
    ref, _, closing = LAB["design"]["find"]()
    base = set(ENDS) | set(ref + closing) | {164, 189}
    for route in LAB["design"]["base"].values():
        base.update(route)
    near = LAB["physics"]["chart"]
    working = sorted(base | {v for u in base for v in near(u)})
    watched = sorted(set(working) | {v for u in working for v in near(u)})
    result = {}
    for key, bank, loc, site, _ in LAB["openings"](width):
        words = all_flights[key]
        path = R["free_path"](words, 1950)
        j = path.index(site)
        if path[j - 1] != path[j + 1]:
            continue
        assert set(watched) <= loc.keys()
        shot = LAB["reserve"](bank, {loc[1950]: 2})
        opening = LAB["pages"](shot, loc)
        LAB["advance"](shot, {loc[1950]: 1}, limit=0)
        while shot.credit[loc[site]] == bank.credit[loc[site]]:
            assert not shot.settled
            LAB["advance"](shot, limit=1)
        cut = LAB["increments"](opening, LAB["pages"](shot, loc))
        assert R["free_path"](cut, 1950) == path[: j + 1]
        control = LAB["reserve"](shot, {})
        LAB["advance"](control)
        assert LAB["increments"](opening, LAB["pages"](control, loc)) == words
        rows = {}
        for buyer in (None, *ENDS):
            pages = S["survey"](shot, working, watched, loc, buyer, 384)
            rows[str(buyer)] = {str(h): v for h, v in pages.items() if v}
        result[key] = {"cut": cut, "survey": rows}
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    rows = acquire(2)
    assert rows == acquire(3)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "ranges.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        len(rows),
        "same-cut range surveys and free-continuation controls on both collars",
    )
