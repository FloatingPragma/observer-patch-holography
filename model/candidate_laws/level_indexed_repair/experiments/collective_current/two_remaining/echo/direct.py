"""Stationary rate transfer along direct payments, with no relay timetable."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHELLS = HERE.parents[3] / "openRSI" / "thermal" / "shells"
D = run_path(str(SHELLS / "marked_time.py"))
M = D["M"]
LINKS = ((8, 19), (8, 21), (21, 38), (38, 23), (23, 40))


def first(row, rev, amount):
    grants, start, *laps = row
    assert grants == [amount, 1040 - amount, 0, 0, 0, 0]
    assert start == [121, 122] and len(laps) == 104
    counts = tuple(sum(len(pair[i]) for _, pair in laps) for i in (0, 1))
    words, marks = laps[0]
    books = D["DECODE"](words, rev)
    out = {}
    for u, entries in books.items():
        stamps = iter(marks[int(u == 40)] if u in (19, 40) else [])
        raw = bytes.fromhex(words[list(M["D"]).index(u)])
        out[u] = [
            (v, code, next(stamps) if u in (19, 40) and v > 0 else None)
            for v, code in zip(entries, raw, strict=True)
        ]
        assert next(stamps, None) is None
    return counts, out


def verify():
    rows = M["W"]["R"]["read"](SHELLS / "modular_source.json.gz", M["DIGEST"])
    for rev, (key, *panel) in zip((False, True), rows, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118]
        left, a = first(panel[1], rev, 115)
        right, b = first(panel[7], rev, 728)
        assert left == (11364, 21084) and right == (18720, 13728)
        common = {}
        for u in a:
            prefix = []
            for x, y in zip(a[u], b[u]):
                if x != y:
                    break
                prefix.append(x[0])
            common[u] = prefix
        sizes = [min(common[u].count(-v), common[v].count(u)) for u, v in LINKS]
        assert sizes == [34, 34, 17, 17, 36]
        assert all(3 not in pair and 10 not in pair for pair in LINKS)
        ratio = Q(right[0] * left[1], right[1] * left[0])
        assert ratio == Q(26355, 10417)
        assert ratio > Q(104637, 95363) ** (2 * len(LINKS))


if __name__ == "__main__":
    verify()
    print("Both priorities, five direct links and the interval error checked.")
