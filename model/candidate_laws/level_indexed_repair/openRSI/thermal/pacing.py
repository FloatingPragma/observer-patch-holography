"""Compare two supported pacing rules on all the raw endpoint histories."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "shells/fronts.py"))
H = F["H"]
R = F["R"]
DIGEST = "8db2030ecaf04496c9cb6115f0dc88ffdb2c63ad277914e8adfa22236197ab50"


def join(row, rev):
    (a, x, b, y), start, *blocks = row
    assert (a, b) == (3, 10)
    # The eight payment words are checked per block. Opposite marks must
    # agree with the causal order of the concatenation without any resets.
    hands, predicted = H["regenerate"](True, rev, 0, (x, y, 0, 0, -1))
    assert hands == list(H["S"]["START"][0])
    assert all(w == predicted for w, _ in blocks)
    words = [s * len(blocks) for s in predicted]
    raw = [[v for _, stamps in blocks for v in stamps[j]] for j in (0, 1)]
    marks = F["clip"](raw, start)
    F["audit"](words, rev, marks)
    return words, raw, marks


def common(a, b):
    return next(
        (i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b))
    )


def agree(first, other, n):
    w, raw, _ = first
    v, stamps, _ = other
    for side, j in enumerate((0, 7)):
        assert common(w[j], v[j]) >= 4 * n  # two hex characters per signed entry
        assert common(raw[side], stamps[side]) >= n
        assert bytes.fromhex(w[j])[0 : 2 * n : 2] == bytes([3]) * n
        assert all(k < 3 for k in bytes.fromhex(w[j])[1 : 2 * n : 2])


def nested(low, high, left, right, count):
    for j in range(2 * count):
        end = j % 2
        marks = (high if end == 0 else low)[2]
        assert len(marks[end]) * 11 == len(marks[1 - end]) * 15
        left = next(i for i, v in enumerate(marks[1 - end], 1) if v >= left)
        right = marks[end][right - 1]
        assert left < right
    return left, right


def questions(w, rev):
    # Use only answers within the second 520 + 520 purchase.
    lo, hi = R["ticks"](w, rev, (19, 8))
    first = min(j for i, j in lo if i >= 156)
    last = max(j for i, j in hi if i <= 312)
    assert (first, last) == (474 - rev, 934)
    book = bytes.fromhex(w[1])
    receipts = [i for i, k in enumerate(book) if k >= 3]
    ends = [i for i in receipts[first - 1 : last] if book[i + 1] < 3]
    assert (ends[0] + 1, ends[-1] + 1, len(ends)) == (946, 1866, 333)
    assert len(book) == 3 * 936 and 936 < ends[0] < ends[-1] < 1872
    bits = [book[i - 1] >= 3 for i in ends]
    assert sum(x != y for x, y in zip(bits, bits[1:])) == 204


def check():
    old = {tuple(k): r for k, *r in F["read"]()}
    new = R["read"](HERE / "pacing.json.gz", DIGEST)
    assert [r[0] for r in new] == [[rev, 0, 0, 0, 113, 118] for rev in (False, True)]
    for key, tiny, low, high in new:
        rev = key[0]
        rows = old[tuple(key)]
        assert [(r[0], len(r) - 2) for r in (tiny, low, high)] == [
            ([3, 20, 10, 20], 26),
            ([3, 1872, 10, 4368], 1),
            ([3, 4368, 10, 1872], 1),
        ]
        trials = tiny, rows[5], rows[3][:3], rows[7][:3], low, high
        assert all(r[1] == [121, 122] for r in trials)
        s, m, a, b, u, v = [join(r, rev) for r in trials]
        agree(s, m, 156)
        for z in (a, b):
            agree(s, z, 95)
        assert nested(a, b, 2, 92, 12) == (38, 56)
        for z in (u, v):
            agree(m, z, 468)
        assert nested(u, v, 1, 468, 51) == (155, 314)
        for j, n in ((1, 34), (4, 32)):
            assert common(bytes.fromhex(s[0][j]), bytes.fromhex(m[0][j])) == n
        questions(m[0], rev)
        # Alternative dates in the observed order. The preceding opposite
        # mark is enough to check every crossing into this receipt.
        for _, _, h in (s, m, a, b, u, v):
            for j in (0, 1):
                assert all(i > h[1 - j][k - 1] for i, k in enumerate(h[j], 1) if k)
        date = [i + v for i, v in enumerate(m[2][0], 1)]
        assert [date[i - 1] for i in range(2, 93, 6)] == list(range(3, 184, 12))
        assert [date[i - 1] for i in (1, 156, 312, 468)] == [1, 310, 622, 934]
        print(
            "priority reversed", rev, "156 and 468 matches, 333 readings, 204 changes"
        )
    q = Q(15, 11)
    assert (q**12 - 1) / 4 > Q(1008, 100)
    assert 7406742 < q**51 < 7406743
    assert Q(10218, 10000) ** 51 > 3
    assert 204 * q**51 > 1510000000


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
