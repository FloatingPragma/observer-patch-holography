"""Run the registered two requests, changing only when R writes the replies."""

import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
F, P, R, B = 62737, 63112, 62742, 62832
CLOCKS = (F, 63206, 62725)
KEEP = {F, P, R, B, 63201, 62739, 62748, 62741, *CLOCKS}


def collect(bank, ix, roster, reverse, wait):
    from continuation import reserve, advance_reserved

    end = reserve(bank, {})
    advance_reserved(end, {}, reverse=bool(reverse))
    assert end.settled
    names = {i: u for u, i in ix.items() if end.a.active[i]}
    near = {u: [names.get(v) for v in end.near[i]] for i, u in names.items()}
    groups = LAB["groups"](near)
    keep = KEEP.union(*(near[u] for u in CLOCKS))
    assert keep <= {F, B} | groups[P] | groups[R]
    assert all(1 <= bank.a.stock[ix[u]] <= 4 for u in keep)
    books = {}
    for u in keep:
        i = ix[u]
        books[u] = [near[u], [names.get(v) for v in end.priority[i]], end.words(i).tobytes().hex()]
    return dict(books=books, arms=[sorted(group & keep) for group in (groups[P], groups[R])])


def acquire(radius, rev, wait):
    design = ("three", 2, 1, radius, rev, "last", "three")
    trial = LAB["LAB"]["native_trial"](design, wait, survey=collect, blind=True)
    row = trial["cuts"]
    for u in set(row["books"]) & set(trial["books"]):
        assert row["books"][u][2].startswith(trial["books"][u])
    return dict(**row, authored=trial["authored"])


def check(record):
    rows = {}
    for radius in (52, 48, 56, 60, 68, 72):
        for rev in (0, 1):
            rows[f"{radius}/{rev}"] = {wait: acquire(radius, rev, wait)
                                      for wait in ("plain", "prompt", "pilot", "period")}
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "dates.json.xz"
    if record:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print(len(rows), "sets of four settled exposures reproduced")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create a missing archive.")
    check("--record" in sys.argv)
