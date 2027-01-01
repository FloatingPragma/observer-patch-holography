"""Check every observed cycle, the two price conversions and a finite error bound."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().parents[5]
R = run_path(str(SOURCE / "read.py"))


def cycle(word, pattern, flips):
    d = len(pattern)
    assert len(word) == 64
    assert "".join(map(str, word[:d])) in pattern * 2
    assert word == word[:d] * (64 // d)
    # Witness each separation on actual dates, without wrapping the book.
    for k in range(1, d):
        assert any(u != v for u, v in zip(word[:-k], word[k:], strict=True))
    for j in range(len(word) - d):
        assert word[j] == word[j + d]
        assert sum(word[q] != word[q + 1] for q in range(j, j + d)) == flips
    return Q(d - 1, 2 * d)


def check():
    # This replay checks both purchase copies, all leaf marks and every transfer.
    results = R["check"]()
    raw = decompress((SOURCE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    labs = json.loads(raw)
    assert [lab["sites"][0] for lab in labs] == [662994, 1728332]
    n = trips = 0
    for lab in labs:
        p, h, d, s, _, f, _ = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        for arm in ("free", "F", "Y"):
            books = lab["runs"][arm]["words"]

            def received(v, u):
                groups = R["groups"](bytes.fromhex(books[str(v)]))[24:88]
                slot = 3 + chart[v][1].index(u)
                return tuple(row.count(slot) for row in groups)

            assert received(p, h) == (1,) * 64
            es = cycle(received(p, s), "10010100", 6)
            ef = cycle(received(p, f), "1110", 2)
            (bp, bd, outside), _, delays, _ = results[p, arm]
            nx, ny = (counts.total() for _, counts in delays)
            assert (nx, ny) == (8, 16)
            trips += nx + ny
            fast = 3 * 64 - bd - outside
            slow = 2 * 64 - bp - fast
            assert fast == sum(received(p, f)) == sum(received(d, f)) == 48
            assert slow == sum(received(p, s)) == 24
            ws, wf = Q(slow, nx), Q(2 * fast, ny)
            assert (ws, wf) == (3, 6)
            assert (es, ef) == (Q(7, 16), Q(3, 8))
            assert (es * 8, ef * 4) == (Q(7, 2), Q(3, 2))
            assert (wf / ws) / (ef / es) == Q(7, 3)
            best = 2 / (ws / es + wf / ef)
            assert (best * ws / es, best * wf / ef) == (Q(3, 5), Q(7, 5))
            n += 1
    assert (n, trips) == (6, 144)
    # pi > 3.1 suffices to exclude uniform two percent error on the slow stream.
    eps = Q(1, 50)
    assert 36 * (1 + Q(400, 961)) * eps * (1 - eps) < 1
    print(n, "releases,", trips, "returns, minimum budgets", es, ef, "best rate", best)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
