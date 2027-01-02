"""Limits of a local prediction by relay 23 on the seed-1486 threshold menu."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "two_readings.py"))
T, J = R["T"], R["J"]
S, forecast = T["S"], R["FIT"]["forecast"]
first = run_path(str(HERE / "phase_clock.py"))["first_influence"]
NEW = ((113, 117), (115, 120))
DIGEST = "246f033710c88e8f7a8dcc7cea76bf6d50edf40de3bbefd3dd5d2bc24d76e2ea"


def cases():
    for p, s, a, c in product((False, True), (0, 4, 10, 17), (0, 1), (0, 1)):
        for e, f in NEW:
            yield p, s, a, c, e, f


def archive(panel):
    # Read archived panels even on --native. Only the two new controls are rebuilt.
    data = decompress(panel.get("OUT", panel.get("ARCHIVE")).read_bytes())
    assert sha256(data).hexdigest() == panel["DIGEST"]
    return json.loads(data)


def local(w, s):
    """Only signed contacts at 23. No grants, instructions or carried counts."""
    g = w[S["receipt"](w, 60 + 6 * s)] >= 3
    j = S["receipt"](w, 117 + 6 * s)
    q = w[j : j + 6]
    original = q[0] == 0 and min(q[1:4]) >= 3
    four = g and q[:4] != bytes((0, 1, 3, 4))
    six = g and (original or q.count(0) == 2 or q[1:3] == bytes((3, 5)))
    return g, j, original, four, six


def read(key, raw, at19):
    p, s, a, c, e, f = key
    books = tuple(map(bytes.fromhex, raw))
    g, j, old, four, six = local(books[4], s)
    gap = S["sample"](books[5], 10, 54 + 3 * s, check_rates=True)
    assert g == (gap == 1) == (a == c)
    z = at19[41 + 2 * s] - 40 - 2 * s
    assert six == z, (key, books[4][j : j + 6], z)
    return books, books[4][: j + 5], old == z, four == z, z


def sixth(books, prefix, p, s, a, c):
    links = T["D"]["P"]["G"]["ROUTES"](p, books)
    # The sixth entry is relevant in the matched comparison only for gap one.
    k = first(books, links, len(prefix), 4)[0]
    assert k == 42 + 2 * s + (a ^ c)


def controls():
    U = run_path(str(HERE / "check_uneven.py"))
    C = run_path(str(HERE / "three_clocks.py"))
    regular = archive(T) + archive(C) + archive(U)
    assert len(regular) == 704
    for row in regular:
        _, _, old, four, _ = read(row[:6], row[7], row[8][0])
        assert old and four
    score = Counter()
    earlier = {}
    for row in archive(R):
        p, s, a, c, e, f = row[:6]
        books, prefix, old, four, z = read(row[:6], row[7], row[8][0])
        assert four
        score[old] += 1
        assert old == ((e, f) not in R["LOWER"] + R["UPPER"] or a != c)
        if (e, f) == (115, 118):
            assert z == (a == c)
            assert books[4][len(prefix)] == 0
            sixth(books, prefix, p, s, a, c)
            earlier[p, s, a, c] = prefix
    assert score == {True: 224, False: 64}
    print("704 original and 288 two-reading settings. Four entries and memory pass.")
    return earlier


def new(earlier):
    native = {}
    if "--native" in sys.argv:
        rows = list(T["acquire"](jobs=cases(), orders=R["orders"], stop_at=R["stop"]))
        payload = json.dumps(rows, separators=(",", ":")).encode()
        assert sha256(payload).hexdigest() == DIGEST
        native = {tuple(row[:6]): row for row in rows}
        assert len(native) == 64
    for key in cases():
        p, s, a, c, e, f = key
        raw, reports, grants, *_ = forecast(*key, R["orders"](*key[1:]))
        if native:
            log, words, at19, at40, _ = native[key][6:]
            assert raw == words and sorted(log) == sorted(grants)
            assert (reports[0], reports[7]) == (at19[0], at40[0])
        books, prefix, old, four, z = read(key, raw, reports[0])
        assert J["paths"](J["C"]["capture"](p, s, books), books) == (1, 0)
        assert reports[7][40 + 2 * s] == 39 + 2 * s and z == 0
        if (e, f) == (113, 117):
            assert old and four
        else:
            assert four == (a != c)
            assert prefix == earlier[p, s, a, c]
            assert books[4][len(prefix)] >= 3
            sixth(books, prefix, p, s, a, c)
    print("64 new controls.", "Native and chart." if native else "Chart only.")


def grid():
    # Direct opening, zero shift, both priorities and gaps. Chart projections only.
    for p, c, e, f in product((False, True), (0, 1), range(110, 121), range(114, 123)):
        key = p, 0, 0, c, e, f
        raw, reports, *_ = forecast(*key, R["orders"](*key[1:]))
        read(key, raw, reports[0])
    print("396 chart settings. Six entries and memory pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    new(controls())
    grid()
