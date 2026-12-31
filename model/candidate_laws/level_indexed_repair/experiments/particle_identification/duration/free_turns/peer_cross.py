"""Cross two returns to bound an interval without triggered funding."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "peer_span.py"))


def proposed(start, stop, n=1, extra=None):
    if extra is None:
        extra = {("A", "B"): 12, ("B", "A"): 2}.get((start, stop), 2*(n-1))
    launch = [178, 139, 102, 137, 104, 141]
    if start == "A":
        launch += [180, 141, 112, 141]
    launch += [104, 75, 54 if start == "A" else 48]
    returns = {1: [79], 2: [79, 110, 79],
               7: [79, 110, 147, 188, 147, 110, 83, 114, 83, 56, 83, 110, 79]}
    sides = {"A": [33, 52, *returns[n], 52, 35, 18], "B": [29, 14, 5, 0]}
    inside = launch + sides[start]
    if start != stop:
        inside += [7, 16] + sides[stop]
    inside += [9, 20] if stop == "A" else [3, 8]
    right = [102, 139, 106, 143, 174]
    right += {0: [135, 100], 2: [135, 170, 131, 96],
              12: [219, 264, 215, 260, 213, 168, 133, 98, 129, 94, 67, 44, 69, 96]}[extra]
    right += [71, 46, 27, 12, 25, 10, 3, 8]
    if stop == "A":
        right += [19, 6, 1, 2, 9, 20]
    settings = {7: 16, 16: 29 if start == "A" else 33, 56: 83, 9: 20, 20: 37}
    for path in (inside, right):
        for u, v in zip(path, path[1:]):
            settings.setdefault(u, v)
    return tuple(settings.items())


def acquire(paired):
    settings = {s: proposed(*s) for s in ("AA", "BB", "AB", "BA")}
    settings.update(AA2=proposed("A", "A", 2), AA7=proposed("A", "A", 7),
                    early=proposed("A", "A", 1, 2), late=proposed("A", "A", 2, 0))
    if paired:
        settings = {key: ((102, 139),) + tuple((u, v) for u, v in turns if u != 102)
                    for key, turns in settings.items()}
    cases = {}
    for bank, reverse in LAB["S"]["openings"]():
        for key, turns in settings.items():
            row = LAB["run"](bank, reverse, turns, ((178, 1), (102, 1)))
            assert cases.setdefault(key, row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    parser.add_argument("--paired", action="store_true", help="Start 102 at 139.")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(args.paired), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("peer_paired.json.gz" if args.paired else "peer_cross.json.gz")
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
