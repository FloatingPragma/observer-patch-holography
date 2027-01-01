"""Two closer fixed-volume drives. Compose cleared transitions at A's receipts."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
CP = run_path(str(ROOT / "control.py"))
E = CP["E"]
A, B, C, D = range(4)
P = -1
SINK = 4
# 00,10,01,11
DRIVES = {
    "base": (1, 1, 1, 1),
    "four": (6, 4, 9, 6),
    "nine": (18, 26, 9, 13),
    "interior": (180, 148, 225, 185),
    "smaller": (5742, 5676, 5829, 5762),
    "larger": (2760, 2806, 2700, 2745),
}


def flags(state, doors, w):
    x, z = E["flags"](E["sample"](state, doors, w)[0])
    return int(x) + 2 * int(z)


def feeder(row):
    """At most three single grants at P, then at most one from A."""
    ids = row["sites"] + [row["sink"]]
    near = [[ids.index(i) for i in line] for line in row["doors"][:3]]
    assert [sorted(v) for v in near] == [[1, 7, 7], [0, 2, 7], [1, 3, 7]]
    for start in product(range(3), repeat=3):
        h = list(start)
        for grant in range(1, 5):
            i = 2
            while i not in (3, 7):
                j = near[i][h[i]]
                h[i] = (h[i] + 1) % 3
                i = j
            if i == 3:
                break
        assert grant <= 3
        i = 2
        while i not in (3, 7):
            j = near[i][h[i]]
            h[i] = (h[i] + 1) % 3
            i = j
        assert i == 7


def advance(state, doors, sites, repeat):
    """A receives from P. On clearance the laboratory can add five grants."""
    hand = list(state)
    counts = Counter()
    hold = tuple(v for v in range(4) for j in doors[v] if j == SINK)
    assert len(hold) == 5
    for grants in ((A,), hold) if repeat else ((A,),):
        extra = [grants.count(i) for i in range(4)]
        lane = 0
        while any(extra):
            for i in range(4):
                if sites[i] % 2 == lane:
                    for _ in range(min(extra[i], 3)):
                        hand[i] = (hand[i] + 1) % 3
                        j = doors[i][hand[i]]
                        counts[i, j] += 1
                        extra[i] -= 1
                        if j in range(4):
                            assert sites[j] % 2 != lane
                            extra[j] += 1
            lane = 1 - lane
    assert counts[A, P] <= 1
    if repeat:
        assert counts == Counter((i, v) for i in range(4) for v in doors[i])
    return tuple(hand)


def check_trial(row, reference):
    w, doors, words, n, over = E["R"]["replay"](row)
    assert over == 0
    base = E["R"]["trips"](doors, words, n)[81:136]
    assert len(set(base)) == 55 and all(None not in s for s in base)
    feeder(row)
    selected = (doors[A].index(P), doors[B].index(SINK), doors[C].index(SINK))
    cells = defaultdict(lambda: defaultdict(set))
    classes = Counter()
    for s, t in zip(base, base[1:] + base[:1], strict=True):
        assert advance(s, doors, row["sites"][3:], False) == t
        assert advance(s, doors, row["sites"][3:], True) == s
        cells[s[A], s[C]][s[B]].add(s[D])
        classes[flags(s, doors, w), s[:3]] += 1
    # Flags 10,01 and 11 give five, five and three independently
    # partitionable central triples. The unflagged eight drop out.
    assert Counter((f, c) for (f, _), c in classes.items()) == {
        (0, 3): 8,
        (1, 3): 5,
        (2, 2): 5,
        (3, 2): 3,
    }
    for g in cells.values():
        assert len(set(map(len, g.values()))) == 1
    for name, (m, mx, mz, mxz) in DRIVES.items():
        assert mx * mz == m * mxz
        counts = Counter({s: DRIVES[name][flags(s, doors, w)] for s in base})
        if name in CP["SETTINGS"]:
            measured = CP["trial"](row, w, doors, base, name)[0]
            assert counts == Counter(measured)
        assert counts.total() == 55 * m
        triple = sum(k for s, k in counts.items() if s[:3] == selected)
        pair = sum(
            k for s, k in counts.items() if s[A] == selected[A] and s[C] == selected[C]
        )
        assert (triple, pair) == (3 * m, 9 * m)
        if name in ("larger", "smaller"):
            # Delete one repeat on the first doubly flagged group.
            t = next(s for s in base if flags(s, doors, w) == 3)
            assert t[:3] != selected and counts[t] > 1
            assert F(triple, counts.total() - 1) != F(3, 55)
        # Compare eligible B menus, without assuming the area law.
        menus = Counter()
        for s, k in counts.items():
            g = cells[s[A], s[C]]
            menu = tuple(sorted(doors[B][i] for i in g))
            menus[menu] += k
        a = 2 + F(mx, m)
        c = 2 + F(2 * mz, 3 * m)
        assert 3 * a * c - a - c == F(55, 3)
        assert menus == {
            (4,): 3 * m,
            tuple(sorted((2 - w, 4))): 6 * (a - 1) * m,
            tuple(sorted((w, 4))): 6 * (c - 1) * m,
            (0, 2, 4): 9 * (a - 1) * (c - 1) * m,
        }
        assert reference.setdefault(name, (a, c, counts.total())) == (
            a,
            c,
            counts.total(),
        )


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    reference = {}
    cases = 0
    for row in json.loads(raw):
        if row["funds"] == 5400:
            check_trial(row, reference)
            cases += 1
    assert cases == 12
    print("All 12 openings, 660 ordinary advances and repeat checks.")
    for name, (a, c, n) in reference.items():
        print(name, a, c, n)
    return reference


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
