"""Match the paid directions, data bits and local ordinals from the deposited books."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V, A, B, C, DETECTOR = 32674326, 32674323, 32674325, 32674321, 32674332
DONORS = {"A": A, "B": B}


def decode(case):
    debts, credits, words = Counter(), Counter(), {}
    for site, (raw, near, priority) in case["books"].items():
        u = int(site)
        row = words[u] = []
        for byte in bytes.fromhex(raw):
            slot, mark = byte % 8, byte // 8
            assert slot < 6
            if slot < 3:
                v = near[slot]
                debts[u, v, mark] += 1
                row.append(("issue", v, mark))
            else:
                v = priority[slot - 3]
                credits[v, u, mark] += 1
                row.append(("credit", v, mark))
    assert debts == credits
    return words, debts.total()


def main():
    contrasts = {"direct": 3, "mixed": 0, "mixed-returned": 0}
    inherited = run_path(str(HERE.parent / "read.py"))
    assert inherited["WEIGHT"][V] == 1 and all(
        inherited["WEIGHT"].get(u, 0) == 0 for u in (A, B, C)
    )
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    for priority, arms in archive.items():
        reports, totals = {}, {}
        assert set(arms) == {
            *contrasts,
            "AA",
            "AB",
            "BA",
            "BB",
            *("marked-" + s for s in contrasts),
            *("two-marks-" + s for s in ("AA", "AB", "BA", "BB")),
        }
        for key, arm in arms.items():
            case = key.removeprefix("marked-").removeprefix("two-marks-")
            admitted = arm["grants"].count(V)
            intake = [u for u, v, d, c, keep in arm["sales"] if v == V and keep]
            assert admitted + len(intake) == 3 and len(intake) == arm["intake"]
            assert [c for u, v, d, c, keep in arm["sales"] if v == V] == list(
                range(1, len(intake) + 1)
            )
            if case == "direct":
                assert not intake
            elif case.startswith("mixed"):
                assert intake == [A, B]
            else:
                assert intake == [DONORS[c] for c in case]
            # A true single intake on each conditioned contrast, including
            # identical two prior sales, retirement choices and ticket ordinals.
            if case in ("AA", "BA"):
                assert arm["sales"][:-1] == arms[case[0] + "B"]["sales"][:-1]
                assert arm["grants"][:-1] == arms[case[0] + "B"]["grants"][:-1]
            assert arm["release"] == [[V, A, 1, 1], [V, B, 2, 1], [V, C, 3, 1]]
            half = admitted - len(intake) * Fraction(1, 2)
            candidates = {
                admitted + sum(a if u == A else -1 - a for u in intake) for a in (-2, 1)
            }
            if case in contrasts:
                assert candidates == {contrasts[case]} and half == contrasts[case]
            else:
                assert half == 0 and candidates == (
                    {3, -3} if case[0] == case[1] else {0}
                )
            books, count = decode(arm)
            reports[key], totals[key] = books, count
            label = int(key.startswith("marked-") and bool(intake))
            if key.startswith("two-marks-"):
                label = int(A in intake) + 2 * int(B in intake)
                assert {abs(x) for x in candidates} == {0 if label == 3 else 3}
            assert books[C][:2] == [("credit", V, label), ("issue", 32674416, label)]
            assert not any(v == C for _, v, *_ in arm["sales"])
        assert (
            totals["direct"] == totals["mixed-returned"] == 21 and totals["mixed"] == 17
        )
        assert reports["direct"] == reports["mixed-returned"]
        assert reports["AA"] == reports["BA"] and reports["AB"] == reports["BB"]
        assert reports["AA"] != reports["AB"]
        assert {
            u
            for u in reports["direct"].keys() | reports["mixed"].keys()
            if reports["direct"].get(u) != reports["mixed"].get(u)
        } == {V, A, B}
        for case, payer in (("AA", A), ("AB", 32674335), ("BA", A), ("BB", 32674335)):
            assert reports[case][DETECTOR][0] == ("credit", payer, 0)
            earlier = sum(v == DETECTOR for _, v, *_ in arms[case]["sales"])
            assert earlier == int(case[0] == "A")
        direct_receipts = [p for op, p, _ in reports["direct"][V] if op == "credit"]
        assert direct_receipts == ([A, B] if priority == "0" else [B, A])
        assert not any(op == "credit" for op, _, _ in reports["mixed"][V])
    print(
        "Both priorities: fourteen comparisons, signed predictions, positive payload control and two fresh-book collisions verified."
    )


if __name__ == "__main__":
    assert __debug__
    main()
