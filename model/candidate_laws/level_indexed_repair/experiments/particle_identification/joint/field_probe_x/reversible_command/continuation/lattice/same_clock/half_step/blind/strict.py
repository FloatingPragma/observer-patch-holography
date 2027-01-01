"""Finite check of inquiry positions and N's terminal detector on the mounted chart."""

from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "replay.py"))
LAB = R["LAB"]
N, W, P, Z = LAB["CREW"]
MOUNTS = LAB["read"]("books.json.gz")
CHART = MOUNTS["5/1"]["chart"][str(N)]
assert all(lab["chart"][str(N)] == CHART for lab in MOUNTS.values())
DOORS = [
    tuple(side.index(u) + 3 * j for u in (W, P, Z)) for j, side in enumerate(CHART)
]
reading = R["reading"]
prefix = R["prefix"]


@cache
def step(s, c):
    return R["TEST"]["follow"](s, c, *DOORS)


def apply(s, grants):
    a = bytearray()
    for c in grants:
        s, w = step(s, c)
        a.extend(w)
    return s, bytes(a)


def probe():
    """The last four entries through the third extra receipt suffice."""
    table = {}
    for s in R["CUTS"]:
        t, w = apply(s, "N" * 6)
        assert t == s and sum(b >= 3 for b in w) == 3
        table[prefix(w, 3)[-4:]] = reading(s)
    assert len(table) == 9
    assert len({k[-3:] for k in table}) == 6
    return table


def strict(s):
    """Move the 18 grants anywhere before the original seven-grant correction."""
    by = {}
    for d, e in product("NWPZ", repeat=2):
        before, _ = apply(s, "".join(c + "N" * 6 for c in (d, e, e)))
        (tail,) = (a for a in R["ADJUST"] if apply(before, a)[0] in R["CUTS"])
        target = apply(before, tail)[0]
        assert reading(target) == reading(before)
        for i, j, k in combinations(range(21), 3):
            grants = (
                "N" * i
                + d
                + "N" * (j - i - 1)
                + e
                + "N" * (k - j - 1)
                + e
                + "N" * (20 - k)
                + tail
            )
            end, w = apply(s, grants)
            assert len(grants) == 28 and end == target and sum(c >= 3 for c in w) == 14
            key = prefix(w, 14)
            assert by.setdefault(key, end) == end
    return len(by)


def verify():
    sizes = [strict(s) for s in sorted(R["CUTS"])]
    assert sizes == [1446, 1449, 1332, 1449, 1332, 1446, 1332, 1446, 1449]
    print("Distinct prefixes per fixed opening", sizes)
    print("Probe codes", probe())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
