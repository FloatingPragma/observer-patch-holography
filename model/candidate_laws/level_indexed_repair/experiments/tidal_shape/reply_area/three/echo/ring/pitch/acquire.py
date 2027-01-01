"""Native paired releases for the signed channel comparison."""

from dataclasses import replace
from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
ENGINE = BASE["N"]
READER = run_path(str(HERE.parent / "read.py"))
STARTS = ((1485, ""), (1486, ""), (1485, "00000110"), (1485, "00000012"))


def release(level, priority, seed, start, added):
    ids = BASE["LEFT"][level][: 7 + int(added)]
    ENGINE["SITES"][level] = ids[:-1]
    a, chosen = ENGINE["setup"](level, priority, "long", [ids[-1]], seed)
    assert ids == chosen
    row = dict(
        level=level,
        seed=seed,
        priority=priority,
        start=start,
        sites=ids,
        sink=a.sink,
        doors=a.near[ids].tolist(),
        incoming=a.priority[ids].tolist(),
    )
    if start:
        _, offsets = READER["normalize"](row)
        a.hand[ids] = [(int(start[i]) + offset) % 3 for i, offset in enumerate(offsets)]
    a.stock[ids] = 1
    a.stock[ids[0]] += 3000
    a = replace(a, sources=[ids[0]])
    row["first"] = a.hand[ids].tolist()

    def run(reverse):
        settled = ENGINE["Settlement"](a).advance(reverse=reverse)
        assert settled.settled and all(settled.stock[v] == 1 for v in ids)
        return [settled.words(v).tobytes().hex() for v in ids]

    row["free"] = run(False)
    assert row["free"] == run(True)
    return row


def main():
    rows = [
        release(n, p, seed, start, added)
        for n, p, (seed, start), added in product(
            (2, 202), (False, True), STARTS, (False, True)
        )
    ]
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "free.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print("32 native releases, both traversals agree.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    main()
