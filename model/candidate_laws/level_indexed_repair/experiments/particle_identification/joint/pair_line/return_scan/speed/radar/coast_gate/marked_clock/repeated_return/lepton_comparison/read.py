"""Reconcile every paid word, local ordinal and cumulative cut on the long exposure."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
J, X, B, C, D, A = (R[k] for k in ("J", "X", "B", "C", "D", "R"))
STOPS = (32, 207, 4096)


def roster(n):
    # Measured CODATA values with the stated standard uncertainties. A ten-
    # standard-uncertainty margin leaves all the comparisons below unchanged.
    reported = {
        ("e", "mu"): ("206.7682827", "0.0000046"),
        ("mu", "tau"): ("16.8170", "0.0011"),
        ("e", "tau"): ("3477.23", "0.23"),
    }
    possible = []
    for pair, (mean, u) in reported.items():
        lo, hi = F(mean) - 10 * F(u), F(mean) + 10 * F(u)
        assert lo > 1 and (lo > n or hi < n)
        if lo > n:
            possible.append(pair)
    return possible


def main():
    row = R["load"](HERE / "books.json.gz")
    parent = R["load"](HERE.parent / "books.json.gz")["work/1"]
    assert row["optical"] == parent["launch"] and row["optical"]["start"] == 1940
    assert row["charts"] == parent["charts"] and row["first"] == parent["first"]
    R["registered_charts"](row["charts"])
    assert row["source"] == J and row["cycles"] == 4096
    assert set(row["checkpoints"]) == set(map(str, STOPS))
    cut = {int(u): v.copy() for u, v in row["first"].items()}
    books = {int(u): bytes.fromhex(s) for u, s in row["pages"].items()}
    issued = {u: record[2] for u, record in cut.items()}
    received = {u: record[3] for u, record in cut.items()}
    seen = Counter()
    counts = Counter()
    withdrawals = Counter()
    for n in range(1, 4097):
        for reference in parent["shots"][:8]:
            ev = R["purchase"](cut, row["charts"], J)
            assert ev["parked"] == reference["parked"]
            moves = []
            for real, base in zip(ev["tickets"], reference["tickets"], strict=True):
                u, v, issue, receipt, _, _ = real
                assert real[:4] == base[:4]
                assert books[u][seen[u]] == issue and books[v][seen[v]] == receipt
                seen[u] += 1
                seen[v] += 1
                issued[u] += 1
                received[v] += 1
                assert real[4:] == [issued[u], received[v]]
                counts[u, v] += 1
                moves.append((u, v))
            if (X, J) in moves:
                assert moves == [(J, X), (X, J), (J, B)] and ev["parked"][0][1] == B
            withdrawals[ev["parked"][0][1]] += 1
        assert all(cut[u][:2] == row["first"][str(u)][:2] for u in cut)
        if n in STOPS:
            cp = row["checkpoints"][str(n)]
            assert (
                cp["cut"] == {str(u): v for u, v in cut.items()}
                and cp["grants_at_J"] == 8 * n
            )
            assert counts == {
                (J, B): 3 * n,
                (J, C): 3 * n,
                (J, X): 3 * n,
                (X, J): n,
                (X, D): n,
                (X, A): n,
            }
            assert cp["counts"] == {f"{u}/{v}": k for (u, v), k in counts.items()}
            assert cp["withdrawals"] == {str(u): k for u, k in withdrawals.items()}
            print(
                n,
                "cycles:",
                counts[J, X],
                "incident;",
                counts[X, J],
                "returned and paid B;",
                "massive beam/target pairs",
                roster(n),
            )
    assert (
        all(seen[u] == len(b) for u, b in books.items()) and sum(seen.values()) == 98304
    )
    assert 4096 - F("3477.23") == F("618.77")
    assert 4096 - (F("3477.23") + 10 * F("0.23")) > 616
    assert F(511000, 8192) == F("62.3779296875")
    assert [roster(n) for n in STOPS] == [
        [("e", "mu"), ("e", "tau")],
        [("e", "tau")],
        [],
    ]


if __name__ == "__main__":
    assert __debug__
    main()
