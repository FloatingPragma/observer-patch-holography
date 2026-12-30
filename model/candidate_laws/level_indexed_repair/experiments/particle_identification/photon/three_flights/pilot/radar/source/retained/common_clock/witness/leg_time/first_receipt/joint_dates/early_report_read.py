"""Read opposite orders and two radar bounds directly from the paid tickets."""

import gzip
import json
import sys
from fractions import Fraction as Q
from math import inf
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "mark_report_read.py"))
A, B = READ["A"], READ["B"]


def ratio_bounds(sequence, parents, marks):
    """Date A's nth receipt at n and B's nth at D+14+(n-14)s. Eliminate D."""
    anchors = {(u, i): n for u, items in marks.items() for n, i in enumerate(items, 1)}
    history = {}
    lower, upper = set(), set()
    for event in sequence:
        past = {}
        for parent in parents[event]:
            for u, n in history[parent].items():
                past[u] = max(n, past.get(u, 0))
        if event in anchors:
            v, j = event[0], anchors[event]
            other = B if v == A else A
            if other in past:
                i = past[other]
                if v == B:
                    lower.add((i - 14, 14 - j))
                else:
                    upper.add((j - 14, 14 - i))
            past[v] = j
        history[event] = past
    lo, hi = Q(0), inf
    for c, k in lower:
        for d, m in upper:
            if k == m:
                assert c < d
            elif k < m:
                lo = max(lo, Q(d - c, k - m))
            else:
                hi = min(hi, Q(d - c, k - m))
    assert lo < hi
    return lo, hi


def remove_turn(row, edges):
    removed = {}
    for edge in edges:
        for u, i in edge:
            removed.setdefault(str(u), []).append(i)
    return READ["project"](
        {"raw": row["raw"], "added": {u: sorted(s) for u, s in removed.items()}}
    )


def load(name):
    return json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))


def count_before(marks, event):
    return sum(i < event[1] for i in marks[event[0]])


def run(guide, mark14):
    g = run_path(str(guide))
    ext = run_path(str(mark14))["extremal"]
    early, twin, original = (
        load(s) for s in ("early_reports", "twin_reports", "mark_reports")
    )
    published = g["SOURCE"]["load"](guide.parents[1] / "labels.json.gz")
    assert set(early) == set(twin) == set(READ["OPENINGS"])
    for index, k in enumerate(READ["OPENINGS"]):
        assert (len(early[k]), len(twin[k])) == (16, 4)
        for key, row in (early[k] | twin[k]).items():
            parts = key.split("/")
            ink, live = parts[:2]
            is_twin = len(parts) == 2
            call, mode = (12, "independent") if is_twin else (int(parts[2]), parts[-1])
            single_b = original[k][f"{ink}/{live}/12/16/160/one"]["raw"]
            blank = original[k][f"{ink}/{live}/12/16/160/blank"]["raw"]
            assert READ["project"](row) == blank
            if live == "1" or ink == "3":
                assert blank == published[k][ink if live == "1" else "quiet"]
            seq, pred, marks, books, links, _, interval, _ = READ["dates"](g, ext, row)
            turns = READ["paired_turns"](row, links)
            a_turn = {edge for edge in turns if edge[0][0] == A}
            b_turn = turns - a_turn
            assert len(a_turn) == 3 and len(b_turn) == (0 if mode == "one" else 3)
            assert row["started"][str(A)] == [call, 1]
            ((a_send, b_hears),) = [(s, r) for s, r in a_turn if r[0] == B]
            assert count_before(marks, a_send) == call
            assert count_before(marks, b_hears) == call - 1 + index
            if mode == "one":
                continue
            assert row["started"][str(B)] == [12, 1]
            ((b_send, a_hears),) = [(s, r) for s, r in b_turn if r[0] == A]
            assert count_before(marks, b_send) == 12
            assert count_before(marks, a_hears) == 12 - index
            assert remove_turn(row, a_turn) == single_b
            single_a = (
                original[k][f"{ink}/{live}/12/16/417/one"]
                if is_twin
                else early[k][f"{ink}/{live}/{call}/12/417/one"]
            )
            assert remove_turn(row, b_turn) == single_a["raw"]
            if is_twin:
                if index == 0:
                    assert marks[A][11] < a_send[1] < a_hears[1] < marks[A][12]
                    assert b_hears[1] < marks[B][11] < b_send[1]
                else:
                    assert marks[B][11] < b_send[1] < b_hears[1] < marks[B][12]
                    assert a_hears[1] < marks[A][11] < a_send[1]
            if live == "1":
                ((s, r),) = [
                    (s, r)
                    for r, s in links.items()
                    if (s[0], r[0]) == (A, B) and (s, r) not in a_turn
                ]
                assert marks[A][13 - index] < s[1] and r[1] < marks[B][13]
                assert books[A][s[1]] == ("out", B, int(ink)) and books[B][r[1]] == (
                    "in",
                    A,
                    int(ink),
                )
                assert interval == (-index, 1 - index)
                if not is_twin:
                    assert ratio_bounds(seq, pred, marks) == (
                        Q(1, 2),
                        Q(13 - call - index, 12 - call - index),
                    )
        print(
            k,
            "twelfth receipts:",
            "417 before 160" if index == 0 else "160 before 417",
            "on every dual report; all original pages recovered",
        )
    for n in (1, 2):
        weight = Q(14 - 12, 14 - n)
        assert 0 < weight < 1 and weight * n + (1 - weight) * 14 == 12
    print(
        "No fixed pair of affine clocks fits both early acknowledgements, including unequal periods."
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) not in (1, 3):
        raise SystemExit(
            "Use assertions; optional arguments are guide.py and mark14.py."
        )
    files = (
        [Path(x).resolve() for x in sys.argv[1:]]
        if len(sys.argv) == 3
        else [HERE / "guide.py", HERE / "mark14.py"]
    )
    run(*files)
