"""Reverse priority at 8 only on the paired-issue trials. Follow the very same payments."""

from bisect import bisect_left
from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "read.py"))["R"]
V = Path(D["E"]["__file__"]).parent / "twins/exchange/visits"
C = run_path(str(V / "cancel.py"))
OUT = HERE / "flip.json.gz"


def records():
    raw = decompress((V / "spacings.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["SHA"]
    return [row for row in json.loads(raw) if row[6]]


def collect():
    lab = run_path(str(V / "spacings.py"))
    by_priority = {}
    for pr, pair, h, first, src, m, dose, logs, words, marks in records():
        if pr not in by_priority:
            a = lab["A"]["R"]["A"]["apparatus"](pr)
            slots = a.priority.copy()
            slots[8] = slots[8, ::-1].copy()
            by_priority[pr] = lab["A"]["R"]["SWAP"](replace(a, priority=slots), 40, 19)
        a, idx = by_priority[pr]
        args = (a, idx, pair, h, first, src, m, dose)
        new = lab["release"](*args, False)
        assert new == lab["release"](*args, True)
        log, books, reports = new
        assert list(map(list, log)) == logs and reports == marks
        assert books[:1] + books[2:] == words[:1] + words[2:]
        yield books[1]


def measurements(pr, pair, books, occ):
    paid = C["S"]["D"]["routes"](pr, books)
    path = tuple(C["IDS"].index(i) for i in C["A"]["PATHS"][int(pair[0] == 10)])
    pairs = C["groups"](paid, C["local_positions"](books), path, occ)
    if not pairs:
        return
    _, b, *_ = path
    assert C["IDS"][b] == 8
    direct = [r for r, u, _ in paid[b] if u == 0][occ]

    def read(i):
        assert books[b][i] >= 3
        onward = next(j for j in range(i + 1, len(books[b])) if books[b][j] < 3)
        return bisect_left(paid[b], (i,)) + 1, onward + 1

    ends = (direct, pairs[0][1][2], pairs[0][2][2])
    return pairs, tuple(read(i) for i in ends)


def check():
    rows = records()
    raw = decompress(OUT.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "baf5aed62a67ca06b8e6fac212323e4cc0db51d64c65514b32a5974b786e5c94"
    )
    assert len(rows) == 160
    repeats = Counter()
    counts = Counter()
    examples = {}
    for index, (row, flip) in enumerate(zip(rows, json.loads(raw), strict=True)):
        pr, pair, h, first, src, m, dose, logs, words, marks = row
        b = list(map(bytes.fromhex, words))
        c = b.copy()
        c[1] = bytes(8 - x if x >= 3 else x for x in bytes.fromhex(flip))
        assert [x for x in c[1] if x < 3] == [x for x in b[1] if x < 3]
        shifts = []
        for occ in (0, 1):
            a = measurements(pr, pair, b, occ)
            z = measurements(pr, pair, c, occ)
            if not a:
                assert not z and occ == 1
                continue
            for t1, t2 in zip(a[0], z[0], strict=True):
                assert t1[0] == t2[0]
                for width in (1, 2):
                    assert t1[width][:2] == t2[width][:2]
            assert [x[1] for x in a[1]] == [x[1] for x in z[1]]

            def weighted(data):
                (r, _), (s, _), (t, _) = data
                return 2 * (s - r) + (t - r)

            delta = weighted(z[1]) - weighted(a[1])
            x, y, w = [
                right[0] - left[0] for left, right in zip(a[1], z[1], strict=True)
            ]
            assert x == 0 and y * w > 0 and y * delta > 0
            shifts.append(delta)
            counts[occ, delta] += 1
            examples.setdefault((occ, delta), (index, a[1], z[1]))
        if len(shifts) == 2:
            repeats[tuple(shifts)] += 1
    print(counts)
    assert repeats == {(sign * x, sign * 3): 20 for sign in (-1, 1) for x in (3, 4)}
    print(repeats)
    assert counts == {
        (oc, sign * d): n
        for oc, d, n in [(0, 3, 40), (0, 4, 20), (0, 5, 20), (1, 3, 40)]
        for sign in (-1, 1)
    }
    assert examples[0, 5] == (
        0,
        ((1, 2), (55, 112), (52, 105)),
        ((1, 2), (57, 112), (53, 105)),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit(
            "Enable assertions. Pass --native to rerun or --record to save."
        )
    if sys.argv[1:]:
        raw = json.dumps(list(collect()), separators=(",", ":")).encode()
        print(sha256(raw).hexdigest(), flush=True)
        if "--record" in sys.argv:
            with OUT.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert raw == decompress(OUT.read_bytes())
    check()
