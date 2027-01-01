"""One sign per pair, independent receipt replay and full four-step predictions."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "check.py"))
BASE, Q = OLD["R"]["BASE"], OLD["Q"]
DIGEST = "1422f2c3370336db2189d5c773cb2f2f567738cb2b91cb86d6ad0912ecd3e8db"
ORDERS = ("0123", "1032", "02")


def replay(chart, c, sign, split, early, choice):
    """Original writer and first query, then any further issues within this cell."""
    cfg = sign, sign ^ split, sign ^ split
    standard = {k: u for k, u in c.items() if k != "outlet"}
    quiet, first = BASE["replay"](chart, standard, cfg, 0, 0 if early else choice)
    quiet["outlet"] = b""
    first[str(c["outlet"])] = ""
    order = sorted(c, key=c.get)
    pre = [quiet[k].hex() for k in order]
    words = {k: bytearray.fromhex(first[str(c[k])]) for k in c}
    # X, Y and the extra vacant neighbour start at 7. None writes a page.
    if early:
        pre = [words[k].hex() for k in order]
        edges = (
            [("v", "y"), ("v", "g")]
            if choice
            else [("u", "v"), ("u", "x"), ("v", "y"), ("x", "outlet")]
        )
        for src, dst in edges:
            u, v = c[src], c[dst]
            d = chart[u][0].index(v)
            start = {"u": "v", "v": "u", "x": "outlet"}[src]
            assert (
                d
                == (chart[u][0].index(c[start]) + sum(b % 8 < 3 for b in words[src]))
                % 3
            )
            words[src].append(56 + d)
            words[dst].append(59 + chart[v][1].index(u))
    return pre, [words[k].hex() for k in order]


def question(s):
    if s == 8:
        return 4
    return s | (0x2A8 if s & 3 in (1, 2) else 0) | (0x550 if s & 4 else 0)


def splits(v, fast):
    """Recover each successive difference from the original three-bit permutation."""
    w = v
    for j in range(4):
        nxt = Q["rotate"](v)
        if fast:
            nxt = Q["rotate"](nxt)
        delta = v ^ nxt
        if fast == 1:
            # The original prediction missed the change in bit two.
            delta &= 3
        assert delta & 3 in (0, 3)
        w |= ((delta & 1) | ((delta & 4) >> 1)) << (3 + 2 * j)
        v = nxt
    assert w & 7 == v
    return w


def early_mask(order):
    return sum(3 << (3 + 2 * int(i)) for i in order)


def observe(c, books):
    """Exterior rule. No order, mode, ticket, split or choice as input."""
    x, y = (bytes.fromhex(books[sorted(c.values()).index(c[k])]) for k in "xy")
    mark = (x or y)[0]
    assert 3 <= mark % 8 < 6 and mark // 8 in ((3, 7) if x else (5, 7))
    return int(mark // 8 == 7)


def jobs(series):
    return tuple(bytes(x % 8 for x in bytes.fromhex(w)) for w in series)


def audit(lab):
    chart = {int(k): v for k, v in lab["chart"].items()}
    cells = lab["cells"]
    assert len(chart) == 176 and len(cells) == 11
    assert set(chart) == {u for c in cells for u in c.values()}
    library = lab["library"]
    assert len(library) == 16
    samples, fixed = {}, {}
    for z, d, pre, s in product(range(2), repeat=4):
        key = f"{z}{d}{pre}{s}"
        for j, c in enumerate(cells):
            assert len(c) == 16
            before, final = replay(chart, c, z, d, pre, s)
            assert final == library[key][j]
            assert observe(c, final) == z ^ (d & s & (1 - pre))
            samples[j, z, d, pre, s] = before, final
            # Compare jobs after writing. The private writing orders may differ.
            blank = samples[j, z, d, 0, 0][0]
            gate = jobs([w[len(a) :] for w, a in zip(before, blank, strict=True)])
            paid = jobs([w[len(a) :] for w, a in zip(final, before, strict=True)])
            assert sum(map(len, gate)) == 8 * pre
            assert sum(map(len, paid)) == (4 if pre and s else 8)
            assert fixed.setdefault((j, pre, s), (gate, paid)) == (gate, paid)

    trials = 0
    assert len(lab["runs"]) == 72
    for fast, v, order in product(range(3), range(8), ORDERS):
        run = lab["runs"][f"{fast}{v}{order}"]
        w, z = splits(v, fast), run["signs"]
        assert 0 <= z <= 2047 and len(run["history"]) == len(order) + 1
        for t in range(1 + len(order)):
            stage = run["history"][str(t)]
            pre = early_mask(order[:t])
            assert pre.bit_count() == 2 * t
            assert set(stage["questions"]) == (
                set("048") if order == "0123" else set("17")
            )
            for setting, measured in stage["questions"].items():
                ask = question(int(setting))
                assert len(stage["prefix"]) == len(measured) == 11
                answer = 0
                for j, c in enumerate(cells):
                    code = tuple((bits >> j) & 1 for bits in (z, w, pre, ask))
                    assert samples[(j,) + code] == (stage["prefix"][j], measured[j])
                    answer ^= observe(c, measured[j])
                assert answer == ((z ^ (w & ask & ~pre)).bit_count() % 2)
                trials += 1
    if lab["mount"] == [5, 1]:
        demo = lab["runs"]["010123"]["history"]
        c = cells[4]
        assert (c["x"], c["y"]) == (32671759, 32671792)
        for t, expected in (("0", ["", "3c"]), ("1", ["1b", "3c"])):
            shot = demo[t]["questions"]["4"]
            assert [shot[4][sorted(c.values()).index(c[k])] for k in "xy"] == expected
            assert sum(
                observe(cell, w) for cell, w in zip(cells, shot, strict=True)
            ) == 4 + int(t) * (-1)
    assert trials == 744
    return trials


def fractions(axis, fast, pre, negative=False):
    res = []
    for setting in range(9):
        productive = question(setting) & ~pre
        hits = [
            ((sign.bit_count() + (productive & splits(v, fast)).bit_count()) % 2 == 0)
            for v, sign in Q["enroll"](axis, negative)
        ]
        res.append(F(sum(hits), len(hits)))
    return res


def tables():
    # Every exterior query on the eleven pairs reduces to a three-bit question.
    for fast in (0, 1, 2):
        code = [splits(v, fast) for v in range(8)]
        for selection in range(2048):
            logical = sum(
                ((selection & code[1 << j]).bit_count() % 2) << j for j in range(3)
            )
            for v, w in enumerate(code):
                assert (selection & w).bit_count() % 2 == (v & logical).bit_count() % 2

    original = OLD["R"]["check"]()
    for axis, fast, minus, order in product(
        OLD["ENROLLED"], range(3), range(2), ORDERS
    ):
        tickets = list(Q["enroll"](axis, minus))
        for t in range(1 + len(order)):
            h = fractions(axis, fast, early_mask(order[:t]), minus)
            if fast == 1:
                # Reflection exchanges L,R but leaves M,N fixed.
                k = 2 * t if axis in (1, 2) else 0
                source = fractions(axis, 1, 0, minus)
                perm = (0, 2, 1, 3, 4, 5, 6, 7) if t % 2 else range(8)
                assert h[:8] == [source[x] for x in perm]
                if axis == "T":
                    continue
            else:
                k = (
                    2 * t
                    if fast
                    else (t if order == "0123" else -t if order == "1032" else t % 2)
                )
            turned = tickets
            for _ in range(k % 4):
                turned = [(Q["rotate"](v), z) for v, z in turned]
            target = OLD["means"](original, turned, 0)
            assert h[:8] == [(1 + x) / 2 for x in target]
            assert h[8] == fractions(axis, fast, 0, minus)[4]
            if axis != "T":
                assert (
                    h[
                        0
                        if not axis
                        else OLD["CYCLE"][(OLD["CYCLE"].index(axis) + k) % 4]
                    ]
                    == 1 - minus
                )

    start, end = (fractions("T", 0, m) for m in (0, early_mask("0")))
    lower = start[1] - end[1]
    upper = start[7] + end[7]
    assert (lower, upper) == (F(9, 16), F(5, 16)) and start[7] != end[7]
    assert fractions("T", 0, 8)[4] == start[4] != end[4]
    assert fractions("T", 0, 16)[1] == start[1] != end[1]
    left = fractions(1, 0, early_mask("0"))
    fresh = fractions(4, 0, 0)
    assert left[:8] == fresh[:8] and (left[8], fresh[8]) == (F(5, 8), 1)
    for axis, first, second in ((4, F(1, 4), 1), ("T", F(1, 16), F(13, 16))):
        assert fractions(axis, 1, 24)[4] == second
        assert fractions(axis, 2, 24)[4] == first
        assert fractions(axis, 2, 120)[4] == second
    return tuple(fractions(1, 0, early_mask(o))[4] for o in ("", "0", "1", "01", "02"))


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [lab["mount"] for lab in labs] == [[4, 1], [5, 1], [6, -1]]
    raw = decompress((HERE / "second.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "3323c93b9cdea39e1e571ad9153b10cbac5b6640951fcef4c09376a733126a3d"
    )
    for lab, extra in zip(labs, json.loads(raw), strict=True):
        assert len(lab["runs"]) == 48 and len(extra) == 24
        lab["runs"].update(extra)
    return sum(audit(lab) for lab in labs), tables()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
