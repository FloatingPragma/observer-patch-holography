"""Acquire two-clock transverse echoes from the three isolated 1525 settings."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[2]
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
MODES = ("paced", "fast", "delayed", "blocked")


def measure(bank, law, pay, path, clocks, mode):
    across = len(path) - 1
    route = path + path[-2::-1]
    funds = dict.fromkeys(path, 6)
    funds.update(dict.fromkeys(clocks, 3 * (6 * across + 10)))
    test = law["reserve"](bank, funds)
    law["advance_reserved"](test, funds, limit=0)
    lane = path[0] % 2
    step = at_marker = 0
    tags = []
    while step < 2 * across:
        for endpoint, clock in zip((path[0], path[-1]), clocks):
            if clock % 2 == lane:
                before = int(test.credit[endpoint])
                pay(test, array("i", [clock] * 3))
                assert test.credit[endpoint] == before + 1
                if step == across and endpoint == path[-1]:
                    at_marker += 1
        if mode == "blocked" and step == across and at_marker >= 2:
            break
        held = step == across and (
            mode == "blocked" or mode == "delayed" and at_marker < 2
        )
        u, v = route[step : step + 2]
        if u % 2 == lane and not held:
            door = list(test.near[u]).index(v)
            needed = (door - int(test.hand[u])) % 3 + 1
            issues = needed if mode == "fast" else 1
            pay(test, array("i", [u] * issues))
            if issues == needed:
                assert int(test.words(v)[-1]) & 7 == 3 + list(test.priority[v]).index(u)
                tags.append([u, door, int(test.sent[u, door])])
                step += 1
        lane = 1 - lane
    assert len(tags) == (across if mode == "blocked" else 2 * across)
    return dict(tags=tags, words=law["paid_words"](bank, test))


def run():
    radial = run_path(str(STOCK / "parity/ranging/read.py"))
    geo = radial["load"](CUT / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in geo["sites"].items()}
    routes = run_path(str(HERE / "paths.py"))["register"](sites, radial["rays"](sites))
    law = run_path(str(CUT / "acquire.py"))
    pay = run_path(str(CUT / "source_telemetry/held_work/measure.py"))["pay"]
    base = law["Settlement"](
        law["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    ).advance()
    sector = radial["load"](HERE.parent / "books.json.gz")["trials"]["primary"]
    result = {}
    for h in (9, 4, 6):
        s = law["settle"](base, [3, h])
        source = law["paid_words"](base, s)
        assert any(row["source"] == source for row in sector)
        windows = {}
        for name, install in routes.items():
            if "reason" in install:
                continue
            for way in (0, 1):
                sign = 1 if way == 0 else -1
                for mode in MODES:
                    windows[f"{name}/{way}/{mode}"] = measure(
                        s,
                        law,
                        pay,
                        install["path"][::sign],
                        install["clockPayers"][::sign],
                        mode,
                    )
        touched = {int(h) for row in windows.values() for h in row["words"]}
        starts = {}
        for t in sorted(touched):
            cnt = Counter(int(w) & 7 for w in s.words(t))
            starts[str(t)] = dict(
                credit=int(s.credit[t]), counts=[cnt.get(i, 0) for i in range(6)]
            )
        result[str(h)] = dict(starts=starts, windows=windows)
        print("Settled and mounted setting", h, flush=True)
    return dict(routes=routes, sources=result)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Verified all three sources' complete transverse books.")
