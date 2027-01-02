"""Two local predictions on opening 1486. Add --native for both service traversals."""

from bisect import bisect_right
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "one_period.py"))
PACKET = TEST["PACKET"]
THRESHOLDS = run_path(str(PACKET["EX"] / "thresholds.py"))
DIGEST = "318713f886841a73c09488c2c5c048d859d2771c4870b9702eaf1f38fece20c3"


def grid():
    data = decompress((HERE / "relay_square.jsonl.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = [json.loads(line) for line in data.splitlines()]
    jobs = list(
        product((False, True), (0,), (0, 1), (0, 1), range(112, 120), range(112, 120))
    )
    assert [tuple(row[:6]) for row in rows] == jobs
    if "--native" in sys.argv:
        two = THRESHOLDS["R"]
        assert (
            list(
                two["T"]["acquire"](
                    jobs=jobs, orders=two["orders"], stop_at=two["stop"]
                )
            )
            == rows
        )
    return rows


def contacts(words):
    pos = defaultdict(list)
    for u, book in words.items():
        for i, v in enumerate(book):
            pos[u, v].append(i)
    return pos


def latest(pos, path, cut):
    # Last issue in the causal past, traversing the path backwards.
    for a, b in zip(path, path[1:]):
        i = bisect_right(pos[a, b], cut)
        if not i:
            return -1
        cut = pos[b, -a][i - 1]
    return cut


def frontier(pos, cut):
    return max(
        latest(pos, path, cut) for path in ((40, 23, 10, 3, 8), (40, 23, 38, 21, 8))
    )


def reading(row):
    w = PACKET["books"](row)
    pos = contacts(w)
    s = row[1]
    x = pos[8, 3][19 + s]
    y = pos[8, -19][38 + 2 * s]
    # Check the same event selection without knowing the shift at 8.
    grant = next(j for u, j, _ in row[6] if u == 8)
    assert w[8][:grant].count(-19) == 19 + 2 * s and w[8][:grant].count(3) == 10 + s
    # The preselected rule uses only these two matched entries and the
    # intervening substring. The shortened reader stops just after Y.
    bit = int(x < y or -21 in w[8][y + 1 : x])
    assert bit == int(w[8][:y].count(3) >= 20 + s or w[8][y + 1] == -21)
    other = THRESHOLDS["local"](bytes.fromhex(row[7][4]), s)[-1]
    k = 41 + 2 * s
    delta = row[9][0][k - 1] - (k - 3)
    z = row[8][0][k] - (k - 1)
    assert bit == (delta == 0)
    assert other == z
    # Check the causal cut, in both directions, using all eight books.
    target = pos[40, 23][k - 1]
    last = frontier(pos, target)
    for route in ((8, 3, 10, 23, 40), (8, 21, 38, 23, 40)):
        assert latest(pos, route, y + 1) < target
    assert last - y in {-1: (-8,), 0: (1, 2), 1: (3, 4)}[delta]
    return bit, z, delta, w[8], y, last


def prefix(row, last):
    return TEST["FRAME"]["records"](row)[1][8][: last + 1]


def audit(rows, control=False):
    table = {tuple(r[:6]): r for r in rows}
    counts = Counter()
    pairs = Counter()
    for row in rows:
        bit, z, delta, word, y, last = reading(row)
        counts[delta] += 1
        pairs[bit, z] += 1
        if delta == -1:
            # An opposite answer with the same accessible local prefix.
            key = (*row[:4], 114, row[5] if control else 118)
            other = table[key]
            assert other[9][0][40 + 2 * row[1]] == 38 + 2 * row[1]
            assert prefix(row, last) == prefix(other, last)
    print("Relative counts at 40", counts, "joint answers", pairs, flush=True)
    return counts, pairs


def check():
    panels = list(TEST["panels"]())
    assert list(map(len, panels)) == [384, 64, 256, 288, 12]
    square = grid()
    cases = {tuple(r[:6]): r for r in square}
    repeated = [r for r in panels[3] if not r[1]]
    assert len(repeated) == 72 and all(cases[tuple(r[:6])] == r for r in repeated)
    overlap = set(THRESHOLDS["cases"]()) & cases.keys()
    assert len(overlap) == 8 and all(k[4:] == (113, 117) for k in overlap)
    assert len(cases) - len(repeated) - len(overlap) == 432
    fresh = cases.keys() - overlap - {tuple(r[:6]) for r in repeated}
    assert len(fresh) == 432
    assert Counter(cases[k][9][0][40] for k in fresh) == {37: 52, 38: 160, 39: 220}
    hist = Counter()
    hist.update(reading(row)[2] for panel in panels[:3] + panels[4:] for row in panel)
    assert hist[-1] == 0
    counts, pairs = audit(panels[3])
    assert counts + hist == {-1: 32, 0: 876, 1: 96}
    counts, pairs = audit(square, True)
    assert counts == {-1: 60, 0: 200, 1: 252}
    assert pairs == {(0, 0): 236, (0, 1): 76, (1, 0): 176, (1, 1): 24}
    # Does a local window alone give Z without remembering the earlier bit?
    windows = defaultdict(set)
    mistakes = 0
    for r in square:
        tape = bytes.fromhex(r[7][4])
        bit, j, first, _, z = THRESHOLDS["local"](tape, 0)
        q = tape[j : j + 6]
        bare = first or q.count(0) == 2 or q[1:3] == bytes((3, 5))
        assert z == (bit and bare)
        mistakes += int(z != bare)
        windows[q].add(z)
    assert (mistakes, len(windows), sum(len(v) == 2 for v in windows.values())) == (
        48,
        20,
        2,
    )
    # Three fixed controls in the square. Array positions are zero-based.
    a, b, c = (square[j] for j in (231, 253, 255))
    assert [row[:6] for row in (a, b, c)] == [
        [False, 0, 1, 1, e, f] for e, f in ((116, 119), (119, 117), (119, 119))
    ]
    assert [reading(r)[2] for r in (a, b, c)] == [0, -1, 1]
    (_, _, _, w, y, _), (_, _, _, v, q, _), (_, _, _, t, h, _) = map(reading, (a, b, c))
    assert y == q == h == 232 and w[: y + 1] == v[: y + 1] and w[y + 1] != v[y + 1]
    assert v == t and prefix(b, y + 1) == prefix(c, y + 1)
    print(
        "1004 archival comparisons and 512 native square settings, 432 outside both menus"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
