"""How long must the immediate reply at 18 take on the two clocks at 35?"""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "balance.py"))
R = D["R"]
DIGEST = "be29d0bfc9d9983b3b3b341c335cf0e49b2e8de06cf8004ec26b7b2db008500d"
PEERS = (0, 56, 18, 42, 16)
REFERENCE = [35, 56, 83, 56, 37, 58, 87, 60, 87, 58, 37, 20, 37, 56, 35]
DETOUR = [35, 18, 9, 18, 7, 16, 7, 18, 35]
DEPART = (56, 35, 18)
REPLY = (35, 18, 35)


def gap_pair(marks, peer):
    values = marks[f"35/{peer}"][36:39]
    return values[1] - values[0], values[2] - values[1]


def observe(label, prefix, roster, sink, cases, paths, tables):
    assert set(paths) == cases.keys() == {81, 33, 52}
    assert tables.keys() == {str(h) for h in cases}
    before = R["C"]["joined"](prefix, [])
    assert sum(x >= 3 for x in before[35]) == 36
    # Read 18 before using the signed grant books.
    assert roster[18][0] == [7, 35, 9]
    issues = [x for x in before[18] if x < 3]
    direct = roster[18][0][(issues[-1] + 1) % 3] == 35
    assert direct == (label == R["B"])
    assert (len(issues), issues[-1]) == ((56, 0) if direct else (54, 1))
    assert roster[35][0] == [52, 56, 18]
    assert before[35].count(2) == 12 and before[18].count(1) == 18
    rows = {}
    for h, case in cases.items():
        entry = len(before[h])
        if h == 52:
            assert case["grant"] == [h, entry, 1]
        else:
            assert case["funding"] == {"16": [], "20": [], str(h): [[entry, [1]]]}
        books = R["C"]["joined"](prefix, [case["books"]])
        assert case["books"]["35"] == "0401050203000401"
        reported = tables[str(h)]
        expected = R["reports"](books, roster, sink, {35, *PEERS})
        assert set(reported) == {key for p in PEERS for key in (f"35/{p}", f"{p}/35")}
        assert all(expected[k] == values for k, values in reported.items())
        assert reported["35/56"][36:39] == [21, 24, 24]
        assert reported["35/18"][36:39] == [53, 53, 56]
        assert reported["35/0"][36:39] == [142, 142, 148 if direct else 145]
        assert reported["35/42"][36:39] == [61, 61, 64 if direct else 62]
        t = 79 if h == 52 else 81
        assert reported["35/16"][36:39] == [t, t, 82]
        assert reported["18/35"][53:56] == ([36, 36, 38] if direct else [38, 38, 38])
        path = paths[h]
        i, j, k, _ = D["split"](path, 35)
        assert path.index(18) == j + 1
        assert path[i : j + 1] == REFERENCE
        assert path[j : k + 1] == ([35, 18, 35] if direct else DETOUR)
        cost = D["history"](prefix, roster, path)
        rows[h] = bytes(books[35]), cost(i, j), cost(j, k), reported
    return rows


def compare(source, direct):
    word, ref, long, a = source
    other, reference, short, b = direct
    assert word == other
    for u in PEERS:
        key = f"35/{u}"
        assert a[key][:38] == b[key][:38]
        assert (a[key] != b[key]) == (u in (0, 42))
    # Keys retain each directed ordinal or the full ordinary local turn history.
    assert ref == reference and D["group"](ref) == (14, 14)
    common = long & short
    assert D["group"](common) == (2, 1)
    assert common[35, 18, 13] == common[18, 35, 19] == 1
    assert [k[:3] for k in common if len(k) == 4] == [DEPART]
    extra = long - common
    assert D["group"](extra) == (6, 7)
    assert Counter(k[1] for k in extra.elements() if len(k) == 4) == {
        18: 3,
        9: 1,
        7: 2,
        16: 1,
    }
    assert D["group"](short - common) == (0, 1)
    assert [k[:3] for k in short - common] == [REPLY]
    # A convex mix of the two mark sums. The duration equation is affine in theta.
    for theta in (F(0), F(1, 2), F(1)):

        def ratio(marks):
            x, y = [
                z + (1 - theta) * r + theta * q
                for z, r, q in zip(
                    *(gap_pair(marks, u) for u in (56, 18, 0)), strict=True
                )
            ]
            assert x == 3
            return y / x

        assert ratio(a) == 1 and ratio(b) == 1 + theta
        # Check coefficients of both independent lower bounds and two examples.
        for flight, wait in ((1, 0), (0, 1), (1, 1), (2, 3)):
            floor = (6 + 14 * theta) * flight + (7 + 14 * theta) * wait

            def charge(bill):
                def price(k):
                    if len(k) == 3:
                        return flight
                    return {DEPART: 6 * flight + 7 * wait, REPLY: floor}.get(
                        k[:3], wait
                    )

                return sum(n * price(k) for k, n in bill.items())

            assert charge(ref) == 14 * (flight + wait)
            assert charge(long) == ratio(a) * charge(ref)
            assert charge(short) == ratio(b) * charge(ref)
            assert charge(extra) + theta * charge(ref) == floor
            if flight == wait == 1:
                assert floor == 13 + 28 * theta

                # Control on B. Move the excess to the outgoing flight.
                def rival(bill):
                    total = 0
                    for k, n in bill.items():
                        if k == (35, 18, 13):
                            cost = floor
                        elif len(k) == 4 and k[:3] == DEPART:
                            cost = 13
                        else:
                            cost = 1
                        total += n * cost
                    return total

                assert rival(reference) == charge(ref)
                assert rival(short) == charge(short)
                assert rival(short - common) == 1


def check():
    archive = R["Z"]["load"]("at35.json.gz", DIGEST)
    by_label = {
        label: observe(label, *rest, archive[label]) for label, *rest in R["load"]()
    }
    assert by_label.keys() == archive.keys() == {R["A"], R["B"], R["CONTROL"]}
    assert len({row[0] for panel in by_label.values() for row in panel.values()}) == 1
    for h in (81, 33, 52):
        for label in (R["A"], R["CONTROL"]):
            compare(by_label[label][h], by_label[R["B"]][h])
        print(
            h,
            "matched 35 credits 37-39. Immediate wait at 18 at least 13 or 41 common units.",
        )
    print("All nine grants. Five reciprocal registrations on each.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Use python3 -IBS window.py with assertions enabled.")
    check()
