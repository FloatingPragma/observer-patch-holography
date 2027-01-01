"""Independent registrations at H and the three grids proposed on the smaller grants."""
from bisect import bisect_right
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
BASE = READ["BASE"]
HOME = "b4cea63480947b40de1f7469e605a974eeceb667d5f181da866c1e4c51a9aebb"
# Twice the number of clock slots, doubled positions and direct flight in these units.
GRIDS = [(16, (0, 2, 4, 8, 10, 12), 1),
         (18, (0, 2, 4, 10, 12, 14), 2),
         (18, (0, 4, 6, 10, 12, 14), 1)]


def one(lab, home, tag):
    p, h, _, _, x, _, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    books = {int(k): bytes.fromhex(w) for k, w in lab["runs"][tag]["words"].items()}
    sent, receipts = BASE["match"](chart, books)
    latest, incoming, todo = BASE["project"](books, sent, (p, h, x, y))
    direct, cycles, _, _ = BASE["turns"](books, latest, incoming, (p, h), 104)
    reported = {}
    for leaf, key, index in ((x, "xh", 2), (y, "yh", 3)):
        word = home[key][tag]
        assert word == [bisect_right(receipts[leaf], latest[h, i][index]) for i in receipts[h]]
        k = previous = 0
        for i, q in zip(receipts[h], word, strict=True):
            peer = incoming[h, i][0] == p
            k += int(peer)
            if 1 <= k <= 104 and q > previous:
                assert peer and (leaf, q) not in reported
                reported[leaf, q] = k
            previous = q
    for period, phase, d in GRIDS:
        shift = phase[1 if p == 662994 else 2] + d - phase[4]
        times = {(u, i): n*period + phase[books[u][i-1]] + int(u == h)*shift
                 for (u, i), n in cycles.items()}
        assert all(times[b]-times[a] == d for a, b in direct)
        for (leaf, q), k in reported.items():
            times[leaf, receipts[leaf][q-1]] = (k-3)*period + phase[4]
        BASE["extend"](todo, times, sent, incoming, d, strict=True)
    a, b = (24, 81) if p == 662994 else (25, 79)
    assert reported[x, 35]-reported[x, 11] == 64
    return len(direct), len(reported), reported[y, b]-reported[y, a]


def check():
    source = decompress((HERE / "books.json.gz").read_bytes())
    extra = decompress((HERE / "home.json.gz").read_bytes())
    assert sha256(source).hexdigest() == READ["DIGEST"] and sha256(extra).hexdigest() == HOME
    direct = total = 0
    for lab, marks in zip(json.loads(source), json.loads(extra), strict=True):
        gaps = []
        for tag in ("split", "late", "early"):
            pairs, n, gap = one(lab, marks, tag)
            direct += pairs
            total += n
            gaps.append(gap)
        assert gaps == ([74, 58, 64] if lab["sites"][0] == 662994 else [70, 55, 60])
    assert (direct, total) == (1248, 256)
    return direct, total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
