"""Recover every nonconstant sign moment using only the junction's three receipts."""

from collections import Counter
from functools import lru_cache
from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "verify.py"))
B, J = V["B"], V["J"]
SPLITS = B["V"]
MASKS = (1, 2, 4, 3, 5, 6)
DIRECT = tuple(g + str(i) for g in "ST" for i in range(8))
SETTINGS = DIRECT + tuple("G" + s for s in V["MODES"])
KEEP = (("S2", 0), ("T1", 0), ("G110", 0), ("S3", 1), ("G110", 1), ("G111", 2))
ORDER = tuple(tuple((k + i) % 3 for k in range(3)) for i in range(3))
sign = B["sign"]


def bits(word, doors):
    arrivals = [(b % 8, b // 8) for b in bytes.fromhex(word) if b % 8 >= 3]
    assert sorted(r for r, m in arrivals) == [3, 4, 5]
    assert all(m in (3, 5, 7) for r, m in arrivals)
    return sum(1 << i for i, door in enumerate(doors) if dict(arrivals)[door] == 7)


def read(lab, new):
    u = str(lab["root"])
    assert lab["mount"] == new["mount"] and u in lab["chart"]
    doors = (5, 3, 4) if u == "1028" else (4, 3, 5)
    table = {}
    for v in SPLITS:
        for x in range(8):
            key = f"{v}{x}"
            for s in SETTINGS:
                if s[0] == "G":
                    word = new["trials"][key]["runs"][s[1:]][u]
                else:
                    word = lab["records"][key + str(int(s[0] == "T")) + s[1]][u]
                table[s, v, x] = bits(word, doors)
                assert table[s, v, x] == table[s, v, 0] ^ x
    return table


def send(x, p):
    return sum((x >> k & 1) << i for i, k in enumerate(p))


def undo(y, p):
    return sum((y >> i & 1) << k for i, k in enumerate(p))


def columns(table, s, p):
    return tuple(
        tuple(sign(h & undo(table[s, v, 0], p)) for v in SPLITS) for h in MASKS + (7,)
    )


@lru_cache(None)
def rank(rows):
    return B["B"]["rank"]([[B["F"](x) for x in row] for row in rows])


def normalize(cols):
    # Overall signs on rows do not affect any independence test.
    return tuple(tuple(x * row[0] for x in row) for row in cols)


def lower_bound(table):
    candidates = sorted(
        {
            normalize(columns(table, s, p)[:6])
            for p in permutations(range(3))
            for s in SETTINGS
        }
    )

    def search(chosen, lo):
        if len(chosen) == 5:
            return 1
        total = 0
        for j in range(lo, len(candidates)):
            extended = chosen + [candidates[j]]
            if all(
                rank(tuple(sorted(rows))) == len(extended)
                for rows in zip(*extended, strict=True)
            ):
                total += search(extended, j + 1)
        return total

    assert search([], 0) == 0
    return len(candidates)


def audit(table):
    original = [columns(table, s, ORDER[0]) for s in SETTINGS]

    def ranks(cols):
        return [rank(rows) for rows in zip(*cols, strict=True)]

    assert ranks(original) == [3, 4, 3, 5, 5, 5, 5]
    chosen = [columns(table, s, ORDER[k]) for s, k in KEEP]
    assert ranks(chosen) == [5] * 7

    # Two alternative preparations indistinguishable at all unpermuted settings.
    def control(s, p, d):
        ans = Counter()
        for v in SPLITS:
            for x in range(8):
                y = undo(table[s, v, send(x, p)], p)
                ans[y] += 2 + d * ((v == 1) - (v == 7)) * sign(x & 1)
        assert ans.total() == 80
        return ans

    for s in SETTINGS:
        assert (
            control(s, ORDER[0], 1)
            == control(s, ORDER[0], -1)
            == Counter({i: 10 for i in range(8)})
        )
    assert [
        sum(n for y, n in control("G110", ORDER[1], d).items() if y & 1 == 0)
        for d in (1, -1)
    ] == [48, 32]


def check():
    new = J["SRC"]["archive"](HERE / "books.json.gz", V["DIGEST"])
    old = J["SRC"]["A"]["archive"]()
    inputs = J["pools"]()
    count = 0
    reference = None
    for lab, saved in zip(old, new, strict=True):
        table = read(lab, saved)
        if reference is None:
            reference = table
        assert table == reference
        audit(table)
        for pool in inputs.values():
            for tickets in (pool, J["SRC"]["opposite"](pool)):
                for s, k in KEEP:
                    p = ORDER[k]
                    joint = Counter(
                        undo(table[s, v, send(x, p)], p) for v, x in tickets
                    )
                    assert all(
                        sum(sign(y & h) * n for y, n in joint.items()) == 0
                        for h in MASKS
                    )
                    count += 1
    assert count == 360
    return count, lower_bound(reference)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
