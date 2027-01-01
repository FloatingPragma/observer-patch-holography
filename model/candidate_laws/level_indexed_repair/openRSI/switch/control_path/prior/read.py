"""Score P's earlier repayments against B's door on two further tours."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
CP = run_path(str(ROOT / "control.py"))
E = CP["E"]


def queries(rows, length):
    joint = defaultdict(Counter)
    for bits, door in rows:
        if door != "E":
            joint[bits[-length:]][door] += 1
    assert (
        sum(c["L"] for c in joint.values()) == sum(c["R"] for c in joint.values()) == 3
    )
    plus = minus = optional = success = 0
    for group in joint.values():
        lft, right = group["L"], group["R"]
        success += max(lft, right)
        plus += abs(2 * lft - right)
        minus += abs(lft - 2 * right)
        optional += max(3 * abs(lft - right), lft + right)
    assert optional == plus + minus
    return F(success, 6), F(plus, 9), F(minus, 9), F(optional, 18)


def trial(row):
    w, d, words, n, over = E["R"]["replay"](row)
    assert not over
    states = E["R"]["trips"](d, words, n)
    replies = CP["replies"](row, bytes.fromhex(row["books"][CP["P"]]))
    assert len(replies) == n
    selected = (d[0].index(-1), d[2].index(4))
    labels = {2 - w: "L", w: "R", 4: "E"}
    tours = []
    for t in range(3):
        rows = []
        for i in range(81 + 55 * t, 136 + 55 * t):
            assert replies[i - 1] == int(d[0][states[i][0]] == -1)
            a, b, c, _ = states[i]
            if (a, c) == selected:
                rows.append(("".join(map(str, replies[i - 14 : i])), labels[d[1][b]]))
        assert Counter(y for _, y in rows) == {"L": 3, "E": 3, "R": 3}
        assert queries(rows, 1) == (F(1, 2), F(1, 3), F(1, 3), F(1, 3))
        if w == 2:
            assert queries(rows, 2) == queries(rows, 1)
            assert queries(rows, 3) == (1, 1, 1, 1)
            target = {("101", "L"): 3, ("001", "R"): 3}
        else:
            target = {
                ("101", "L"): 1,
                ("001", "L"): 2,
                ("011", "R"): 1,
                ("101", "R"): 2,
            }
            assert queries(rows, 2) == (F(2, 3), F(5, 9), F(1, 3), F(4, 9))
            assert queries(rows, 3) == (F(5, 6), F(5, 9), F(7, 9), F(2, 3))
        assert Counter((s[-3:], y) for s, y in rows if y != "E") == target
        tours.append(rows)
    # Fit a lookup only on the first tour. Test the shortest suffix that
    # distinguishes all three doors. Earlier candidates must have ties.
    for length in range(1, 15):
        table = defaultdict(set)
        for s, y in tours[0]:
            table[s[-length:]].add(y)
        if all(len(g) == 1 for g in table.values()):
            break
    assert length == (6 if w == 2 else 12 if row["sites"][3] == 3 else 14)
    for rows in tours[1:]:
        for s, y in rows:
            assert table[s[-length:]] == {y}
    if row["sites"] == [6, 19, 8, 3, 0, 5, 10]:
        # The same B prefixes occur at a second neighbour report.
        cuts = list(run_path(str(ROOT / "tick/read.py"))["centres"](row))
        for turn in range(3):
            first = 81 + turn * 55

            def registrations(a):
                return [
                    i for i in range(first, first + 55) if cuts[i][2][:3] == (a, 1, 0)
                ]

            selected_i = registrations(0)
            other_i = registrations(1)
            assert [i - 55 * turn for i in selected_i] == [81, 99, 117]
            assert [i - 55 * turn for i in other_i] == [100, 118]
            assert [cuts[i][3] - 27 * turn for i in selected_i] == [40, 49, 58]
            assert all(
                cuts[i][3] == cuts[j][3]
                for i, j in zip(selected_i[1:], other_i, strict=True)
            )
            assert ["".join(map(str, replies[i - 12 : i])) for i in selected_i] == [
                "001010101001",
                "101010011001",
                "100110010101",
            ]
    return length


def bounds():
    information = run_path(str(ROOT / "discrimination.py"))
    p, q = information["root"]("0.01671167040255711", "0.01671167040255713", 1, 0, 1)
    lo, hi = 1 - 2 * q, 1 - 2 * p
    assert 9 * q < 1 - q
    assert (
        F(".41174918") ** 2
        < 1 - 8 * hi**2 / 9
        < 1 - 8 * lo**2 / 9
        < F(".41174919") ** 2
    )
    assert F(".37789778") < (5 - 4 * hi) / 3 < (5 - 4 * lo) / 3 < F(".37789779")
    assert F(".41174918") - F(".37789779") > F(".03385138")
    assert 11 < F(3, 2) ** 6 < 12


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    counts = Counter(trial(row) for row in json.loads(raw) if row["funds"] == 5400)
    assert counts == {6: 6, 12: 2, 14: 4}
    bounds()
    print("Shortest reply suffix across twelve openings:", counts)
    print("All 216 later doors recovered. Guessing and pass scores verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
