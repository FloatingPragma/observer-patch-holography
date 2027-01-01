"""A held setting at 40 changes both the first response date and its channel."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
ARCHIVE = HERE / "shifted.json.gz"


def acquire(record):
    n = run_path(str(HERE / "acquire.py"))
    engine = n["N"]
    ids = n["LEFT"][202]
    engine["SITES"][202] = ids[:-1]
    result = []
    for priority in (False, True):
        setup, sites = engine["setup"](202, priority, "long", [40], 1479)
        assert sites == ids and setup.hand[40] == 1
        setup.stock[ids] = 1
        setup.hand[40] = 0
        setup = n["replace"](setup, sources=[8])
        data = n["take"](setup, ids, False)
        assert data == n["take"](setup, ids, True)
        result.append(
            dict(
                level=202,
                seed=1479,
                priority=priority,
                sites=ids,
                sink=setup.sink,
                doors=setup.near[ids].tolist(),
                incoming=setup.priority[ids].tolist(),
                first=setup.hand[ids].tolist(),
                **data,
            )
        )
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with ARCHIVE.open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert raw == decompress(ARCHIVE.read_bytes())


def prior(b, c):
    # Dates below start at one. Compare raw local signs and slots in order.
    def first(x, y):
        return next(j for j, (u, v) in enumerate(zip(x, y), 1) if u != v)

    def words(kind, observer):
        return tuple(bytes.fromhex(row[kind][observer]) for row in (b, c))

    for kind, length in (("buyP", 143171), ("buyT", 27222)):
        x, y = words(kind, 1)
        assert x == y and len(x) == length
    assert first(*words("buyP", 4)) == 11
    assert first(*words("buyT", 4)) == (7 if b["priority"] else 9)
    assert first(*words("free", 1)) == (99 if b["priority"] else 100)
    for observer, letter in ((1, 55), (4, 11)):
        x, y = [tuple(bytes.fromhex(p[observer]) for p in r["pulses"]) for r in (b, c)]
        assert first(x, y) == 26 and first(b"".join(x), b"".join(y)) == letter


def check():
    rows = [
        r
        for r in json.loads(decompress((HERE / "books.json.gz").read_bytes()))
        if (r["level"], r["seed"]) == (202, 1479)
    ]
    index = R["catalogue"]()
    for a, b, c in zip(
        rows[::2], rows[1::2], json.loads(decompress(ARCHIVE.read_bytes())), strict=True
    ):
        for key in ("sites", "level", "seed", "priority", "incoming", "doors", "sink"):
            assert b[key] == c[key]
        assert b["first"] == c["first"][:-1] + [1] and c["first"][-1] == 0
        assert R["measured"](b) == R["measured"](c)
        assert [3 * R["M"] * v for v in R["measured"](b)] == [
            104354,
            13612,
            13611,
            104356,
        ]
        assert R["infer"](R["measured"](c))[0]
        for setting, expect in ((b, (38, (0, 0), (1, 0))), (c, (57, (0, 0), (0, 1)))):
            answer = R["forecasts"](index, a, setting)[0]
            assert answer == expect == R["contrast"](R["trace"](a), R["trace"](setting))
        for observer in (1, 4):
            x, y = (R["observation"](r, observer) for r in (b, c))
            cut = next(
                i for i, (u, v) in enumerate(zip(x, y, strict=True), 1) if u != v
            )
            assert cut == 26
        prior(b, c)
        R["replay"](c)
    print("Identical terminal totals. Grant 26 separates left at 38 from right at 57.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"], ["--record"]):
        raise SystemExit(
            "Enable assertions. Optional --acquire repeats, --record writes once."
        )
    if sys.argv[1:]:
        acquire(sys.argv[1] == "--record")
    check()
