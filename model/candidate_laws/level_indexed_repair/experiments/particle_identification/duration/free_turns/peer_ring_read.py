"""Close the two payment paths at the same recorded issue, retaining all paid setup."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

A = run_path(str(Path(__file__).with_name("peer_arc_read.py")))
D, S, K, P, Z, U, V = (A[k] for k in ("D", "S", "K", "P", "Z", "U", "V"))
PINS = {
    "ring": "262aee87d14f2ab450c5295e9486ee96947f68d72cebe5dc3055323f477a0bdc",
    "ring_match": "346880310b34c6b5c1a4702963606705dc8d21094845586e23a4018cc340aa08",
}
SIGNS = {"AA": 1, "BB": -1, "AB": 1, "BA": 1, "AA11": -2}
GATE = (131, 168, 1)


def mounted(name, key, row):
    page = 27 if name == "ring_match" or key in ("AA11", "early", "late") else 26
    return S["mounted"](row, [[131, 47, 1], [133, page, 1]])


def compare(chart, rows, standards, name):
    assert set(rows) == SIGNS.keys() | {"early", "late"}
    inside, guide = Counter(), Counter()
    for key, raw in rows.items():
        row = mounted(name, key, raw)
        K["opening"](chart, row, 168, 131, 133, (131,), (133,))
        adj = D["panels"](chart, row)
        if key in ("early", "late"):
            first, second = (106, 102) if key == "early" else (102, 106)
            K["opening"](chart, row, 139, first, (178,), second)
            continue
        if key.endswith("B"):
            h, left, right, dest = 73, 50, 48, 102
        else:
            h, left, right, dest = 139, 106, 102, 178
        K["opening"](chart, row, h, right, left, (dest,))
        finish = h, dest, 1
        branch = D["span"](adj, GATE, (168, 131, 1), (left, h, 1), finish)
        other = D["span"](adj, GATE, (168, 133, 1), (right, h, 1), finish)
        if key == "BB":
            assert U not in adj
        else:
            part = standards[11 if key == "AA11" else 2]
            assert D["path"](adj, U, V) == part and branch >= part
            branch.subtract(part)
        # Keep negative coefficients until all five meetings have entered.
        for total, terms in ((inside, branch), (guide, other)):
            for label, count in terms.items():
                total[label] += SIGNS[key]*count
    assert Counter(n for n in inside.values() if n) == {1: 32}
    if name == "ring":
        assert sorted(n for n in guide.values() if n) == [-2, -2, 2, 2]
        for label, coefficient in guide.items():
            if coefficient:
                assert (label[1], label[3]) in ((168, 133), (133, 98))
                hand = label[-2] if label[1] == 133 else label[-1]
                assert hand == (("00", ((26, 1),)) if coefficient > 0 else ("0005", ((27, 1),)))
    else:
        assert not any(guide.values())


def check():
    chart, *_ = Z["inputs"]()
    junctions = P["new_cases"](chart, "reroute", A["PINS"]["reroute"])
    standards = {}
    A["transfer"](chart, junctions, D["earlier"](chart), standards, True)
    cases = {k: P["new_cases"](chart, k, pin) for k, pin in PINS.items()}
    for name, rows in cases.items():
        compare(chart, rows, standards, name)
    old, new = cases.values()
    assert {k for k in old if old[k]["books"] != new[k]["books"]} == {"AA"}
    print("Both sets of seven orders hold. Only the matched guide cancels. V plus 32 passages equals 18 g.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    check()
