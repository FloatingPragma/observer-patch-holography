"""Check the report and the two paths through 23 on the same three purchases."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three_probes.py"))
A = run_path(str(HERE / "later_marks.py"))
FIELD = run_path(str(HERE / "field.py"))
G = A["P"]["G"]
S = A["S"]
OUT = HERE / "three_clocks.json.gz"
DIGEST = "6fa00571a336c5131bd9e06b7784cd396ab555a4e3786670044655e5656b2adf"


def cases():
    return product((False, True), (2, 9), (0, 1), (0, 1), (5, 6), ("011", "100"))


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert [tuple(r[:6]) for r in rows] == list(cases())
    if "--native" in sys.argv:
        assert list(T["acquire"](jobs=cases())) == rows
    return rows


def compare(row):
    p, s, a, c, n, bits, log, raw, u, v, bills = row
    b = tuple(map(bytes.fromhex, raw))
    links = G["ROUTES"](p, b)
    g = S["sample"](b[5], 10, 54 + 3 * s, check_rates=True)
    witness = FIELD["witness"]
    answers = []
    for i, bit in enumerate(bits):
        k = 42 + 2 * s + 2 * n * i
        end = S["receipt"](b[0], k) - 1
        x, y = [A["along"](b, links, end, arm) for arm in A["ARMS"].values()]
        stamp = max(x, y)
        incoming = G["positions"](b[7], 2)[stamp - 1]
        target = next(
            j + 1 for j, (_, h, e) in enumerate(links[4]) if h == 7 and e == incoming
        )
        turn = 82 + 4 * s + (4 * n - 1) * i
        index = g - 1 + int(bit)
        offset = ((120, 121, 120, 119), (118, 121, 118, 118))[p][index]
        assert target == 6 * s + (6 * n - 1) * i + offset
        assert (x - stamp, y - stamp) == ((0, 0), (-1, 0), (0, -1), (0, -3))[index]
        assert stamp == turn - 4 + int(bit) * (3 - g) // 2
        assert T["D"]["L"]["last"](b, links, k)[0] == stamp
        witness(
            b,
            links,
            A["FIRST"],
            117 + 6 * s + (6 * n - 1) * i,
            k,
            int(bit) * (3 - g) // 2,
        )
        answers.append((turn, k, x, y, target, stamp, u[0][k - 1]))
    return answers


def check(rows, fresh):
    for row in rows + fresh:
        if row[4] >= 5:
            T["read"](row, False)
        compare(row)
    print(
        len(rows),
        "original and",
        len(fresh),
        "further settings, three returns compared per setting.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(T["records"](), records())
