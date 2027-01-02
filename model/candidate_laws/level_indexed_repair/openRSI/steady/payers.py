"""Three payer streams on one local clock. Read only archived signed books."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
STEADY = run_path(str(HERE / "check.py"))
FULL = LAW / "openwave/anchor_test/full_opening"
READ = run_path(str(FULL / "read.py"))
LOOPS = LAW / "experiments/tidal_shape/loops"
WORD = "ACBACAABBC"
LONG = "ABBABCABABACBBACB"


def dates(word, entries, strict=True):
    t = [entries[c][word[:j].count(c)] for j, c in enumerate(word) if c in entries]
    assert all(x < y if strict else x <= y for x, y in zip(t, t[1:]))
    return t


def calendar(word, settings, strict=True):
    return dates(
        word,
        {
            c: [a + j * b for j in range(word.count(c))]
            for c, (a, b) in settings.items()
        },
        strict,
    )


def pairs(word, fits, left, right):
    for pair, (x, y) in zip(combinations("ABC", 2), fits, strict=True):
        calendar(word, dict(zip(pair, (x, y), strict=True)))
    assert max(STEADY["products"](word)) < 1
    assert not STEADY["feasible"](word, left)
    assert STEADY["feasible"](word, right, strict=True)


def scan():
    raw = decompress((FULL / "scan.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "c6b80dc126781f012c0842e2527d6f50ee84b145fd29a3b85c5dd3e1fad1d910"
    )
    panels = json.loads(raw)
    doors, slots, hands, credits = READ["opening"]()
    assert len(panels) == 2 and slots[27] == [16, 24, 36] and credits[27] == 78
    for flipped, panel in enumerate(panels):
        order = [s[::-1] for s in slots] if flipped else slots
        for index, buyer, word, grants in (
            (21, 8, WORD, [110, 110, 114, 114, 115, 116, 118, 119, 119, 122]),
            (38, 25, "CABACAABBC", [110, 112, 114, 114, 116, 118, 118, 119, 119, 122]),
        ):
            prep, bid, (counts, records) = panel[index]
            assert prep == [25, buyer] and not bid
            _, calculated, _ = READ["run"](doors, order, hands, prep + [0] * 162 + [18])
            assert records == calculated
            assert READ["credits_at_cut"](records[:2], credits)[27] == 78
            marks = [
                (i, order[27][x - 251])
                for i, (_, books) in enumerate(records[2:164], 1)
                for x in bytes.fromhex(books.get("27", ""))
                if x >= 251
            ]
            assert len(marks) == counts[27] == 126
            assert marks[85:95] == list(
                zip(grants, (slots[27]["ABC".index(c)] for c in word), strict=True)
            )
    print("27, both priorities, receipts 164–173:", WORD, "control CABACAABBC")


def ten():
    lo, hi = Q("1.19148788"), Q("1.19148789")
    assert 2 * lo**3 - 2 * lo < 1 < 2 * hi**3 - 2 * hi
    pairs(WORD, [((0, 2), (1, 6)), ((0, 4), (1, 6)), ((5, 4), (0, 7))], lo, hi)
    calendar("CABACAABBC", {"A": (11, 2), "B": (12, 7), "C": (0, 14)})
    dates(
        WORD,
        {"A": [0, 2, Q(7, 2), Q(9, 2)], "B": [2, Q(9, 2), 7], "C": [0, Q(7, 2), 7]},
        False,
    )
    dates(WORD, {"A": [-1, 6, Q(15, 2), 8], "B": [5, 9, 13], "C": [0, 7, 14]})

    def delay(lines, periods, gap):
        t = dates(WORD, lines)
        assert min(b - a for a, b in zip(t, t[1:])) == gap
        for c, p in zip("ABC", periods, strict=True):
            y = [v - j * p for j, v in enumerate(lines[c])]
            yield max(y) - min(y)

    for g in (Q(1, 1000), Q(1, 7), Q(3, 7)):
        j = Q(1, 7) + g
        t = {
            "A": [0, 1 + j, 2 + j, 3],
            "B": [1 + j - g, 3 + g, Q(32, 7)],
            "C": [g, 2 + j - g, Q(32, 7) + g],
        }
        assert list(delay(t, (1, Q(12, 7), Q(16, 7)), g)) == [j] * 3

    def poly(r):
        return r**3 + r**2 + 11 * r - 1

    assert poly(Q("0.09010")) < 0 < poly(Q("0.09011"))
    for r in (Q("0.09011"), Q(1, 10), Q(1, 5)):
        g = poly(r) / (7 + r * r)
        c = (2 + r - 2 * g) / (1 - r)
        b = (2 - r + 2 * g) / (1 + r)
        t = {
            "A": [0, 1 + r, 2 + r, 3],
            "B": [1 + r - g, 3 + g, 2 * c],
            "C": [g, 2 + r - g, 2 * c + g],
        }
        assert list(delay(t, (1, b, c), g)) == [r, r * b, r * c]


def seventeen():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((LOOPS / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    panels = list(run_path(str(LOOPS / "history.py"))["panels"]())
    assert len(panels) == 8
    control = "BA" + LONG[2:]
    for j in (2, 3, 6, 7):
        w, row = panels[j]
        start = row["start"]["90"][0]
        assert start == 13
        arrivals = [(i, v) for i, (inc, v) in enumerate(w[90], 1) if inc]
        report = arrivals[16 - start : 33 - start]
        assert "".join("ABC"[(123, 63, 125).index(v)] for _, v in report) == (
            LONG if j % 2 else control
        )
        if j % 2:
            assert [i for i, _ in report] == list(range(7, 40, 2))
            assert all(not w[90][i - 1][0] for i in range(6, 41, 2))
    pairs(
        LONG,
        [((0, 14), (2, 11)), ((0, 3), (4, 9)), ((0, 6), (13, 14))],
        Q("1.03896"),
        Q("1.03897"),
    )
    for x in (Q("1.03896"), Q("1.03897")):
        assert (3 * x**3 + 8 * x**2 > 12) == (x > Q("1.03896"))
    calendar(control, {"A": (0, 1), "B": (-1, 1), "C": (2, 2)}, False)
    calendar(LONG[:-1], {"A": (0, 28), "B": (4, 22), "C": (52, 61)})
    assert LONG[15:] == "CB"
    print("90, both priorities at 27, receipts 17–33:", LONG, "control", control)


def panel_bounds():
    r = run_path(str(HERE.parent / "clock/returns/three_rates.py"))
    name, rows = next(r["panels"]())
    assert name == "three_probes" and len(rows) == 384
    words = {8: set(), 23: set()}
    for row in rows:
        w = r["decode"](row)
        for u in words:
            words[u].add(tuple(v for v in w[u] if v > 0))
    for u, ids, lower, fitted in (
        (8, [3, 19, 21], (Q(63, 32), Q(2401, 2500), Q(21, 16)), 1),
        (23, [10, 38, 40], (Q(2500, 2601), Q(63, 40), Q(21, 16)), 0),
    ):
        assert all(sorted(set(w)) == ids for w in words[u])
        products = [STEADY["products"](w) for w in words[u]]
        assert tuple(min(p) for p in zip(*products, strict=True)) == lower
        assert max(p[fitted] for p in products) == 1
        print(u, "minima", lower)


def check():
    scan()
    ten()
    seventeen()
    panel_bounds()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
