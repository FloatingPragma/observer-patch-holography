"""The next wait uses only earlier signs. Read every start on each tape."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIX = run_path(str(HERE.parent / "check.py"))
STREAM = FIX["STREAM"]
READER = FIX["READER"]
N = FIX["N"]
M = 1 << 17
GAPS = json.loads((HERE / "gaps.json").read_text())
LONG = "b0edbfcf1a3b73db84b2922d5706cbfa0b5fb8c29dc81cdda7affd9317757f4e"
MAXIMUM = (0, 1, 608, 808, 9013, 56920, 142835, 159327, 162951)


def table():
    assert len(GAPS) == 511 and GAPS[""] == 0
    for d, max_wait in enumerate(MAXIMUM):
        histories = ["".join(x) for x in product("01", repeat=d)]
        if d:
            assert all(0 < GAPS[h] <= M for h in histories)
        assert (
            max(sum(GAPS[h[:i]] for i in range(d + 1)) for h in histories) == max_wait
        )


def walk(signs, depth):
    # A report is a single bit. Holding the prefix as a binary integer
    # with leading 1 avoids converting to strings inside the census.
    rule = [0] + [GAPS[bin(i)[3:]] for i in range(1, 2**depth)]
    cells = [0] * (1 << (depth + 1))
    for start in range(N):
        at = start
        node = 1
        for _ in range(depth):
            at += rule[node]
            node = 2 * node + signs[at]
        cells[node] += 1
    for node in range((1 << depth) - 1, 0, -1):
        cells[node] = cells[2 * node] + cells[2 * node + 1]
        assert cells[node] > 0
        miss = abs(4 * cells[2 * node + 1] - cells[node])
        assert miss == (8 if node >= 256 else 0)
    assert cells[1] == N
    if depth == 9:
        assert all(n % 4 == 0 for n in cells[512:])
        assert all(
            abs(cells[i] - 2 * 3 ** (10 - i.bit_count())) == 2 for i in range(512, 1024)
        )
        assert cells[511] == 8
    else:
        assert cells[-1] == N // (4**depth)
    return cells


def replay(path, digest, deposit, depth, positive):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    rows = json.loads(raw)
    assert [(r["level"], r["reverse_priority"]) for r in rows] == [
        (i, b) for i in (2, 202) for b in (False, True)
    ]
    for row in rows:
        marks = READER["marks"](row, extra=MAXIMUM[depth - 1], deposit=deposit)
        assert len(marks) == N + MAXIMUM[depth - 1]
        assert len(set(marks[:N])) == N
        signs = bytes(positive[(p >> (10 if p & 1 else 1)) & 511] for p in marks)
        cells = walk(signs, depth)
        print(
            row["level"],
            row["reverse_priority"],
            depth,
            "reports, all positive",
            cells[-1],
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    table()
    native, _ = run_path(str(STREAM.parent / "read.py"))["archive"]()
    fixed = FIX["SOURCE"]["table"](native, 1, 0)
    positive = bytes(int(u.bit_count() % 2 == 0) for u, _, _ in fixed)
    assert positive == bytes(32 <= w % 128 < 64 for w in range(512))
    replay(HERE / "long.json.gz", LONG, 1_760_000, 9, positive)
    replay(STREAM / "books.json.gz", READER["DIGEST"], 1_340_000, 4, positive)
