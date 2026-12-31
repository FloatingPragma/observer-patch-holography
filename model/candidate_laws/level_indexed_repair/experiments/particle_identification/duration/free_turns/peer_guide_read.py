"""Read the races from observer 12, then test the calibration using both arms."""

from collections import Counter
import csv
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "peer_series_limits.py"))
S, D, K, P, Z = (B[k] for k in ("S", "D", "K", "P", "Z"))
path, span, panels = (D[k] for k in ("path", "span", "panels"))
PINS = {
    "guide": "375a89d8c914f89326c931e880e99e7beb8034e47f011cb4364ab5afc0c387d2",
    "joint": "997e55d3982cbc887c9d6382c8fe2349e5b0167cf363ea3270f3d76f05c766a0",
}
FIRST, LAST = (170, 131, 1), (10, 25, 1)
FORK, END = (131, 170, 1), (12, 27, 1)
FILL = (266, 185, 144, 187, 148, 113, 140, 105, 74, 80, 72, 51, 45, 66, 120, 157)


def order(local, tape):
    """Stop at the first issue. No elapsed silence or later entries."""
    out, incoming = local
    payers = []
    for op in bytes.fromhex(tape):
        if op < 3:
            assert out[op] == 27
            return {(5,): -1, (5, 25): 0, (25,): 1}[tuple(payers)]
        payers.append(incoming[op-3])
    raise ValueError("Missing first issue at 12")


def read(local, ask):
    first = order(local, ask(3))
    if first == 0:
        return 3
    r = 3+2*first
    return r+order(local, ask(r))


def purchases(row, joint, dose):
    if joint:
        receipts = [[131, 45, 1]] if dose != 1 else []
        if dose:
            receipts.append([135, 44, 1])
    else:
        receipts = [[170, 34, dose]]
    assert row["grants"] == receipts
    assert row["fill"] == [[u, 0, 1] for u in FILL]
    return dict(row, grants=row["fill"]+receipts)


def signals(chart, cases, reference, joint):
    assert len(cases) == (135 if joint else 128)
    marks, comparisons = {}, Counter()
    guides, meetings = {}, {}
    residual = None
    local = chart[12]
    for key, row in cases.items():
        assert row["paid"]["12"] == "010205"
        sign = order(local, row["books"]["12"])
        if key.startswith("solo/"):
            assert joint and sign == 1
            continue
        n, m, r, dose = map(int, key.split("/"))
        assert 0 <= r <= 6 and (dose == 2 or (dose, r) == (1, 3))
        d = n+m-27
        assert sign == (-1 if dose == 1 else (d > r)-(d < r))
        comparisons[dose, sign] += 1
        adj = panels(chart, purchases(row, joint, dose))
        ref = reference[f"{n}/{m}"]
        work = path(adj, S["START"], (0, 5, 1))
        t, u = path(adj, S["X"], S["Y"]), path(adj, S["U"], S["VEND"])
        assert (t, u) == ref and work >= t+u
        if residual is None:
            residual = work-t-u
        assert residual == work-t-u and sum(work.values()) == 78+2*d
        if dose == 1:
            continue
        marks[n, m, r] = row["books"]["12"]
        opening = (131, 135) if joint else ()
        K["opening"](chart, row, 170, *opening, (135,), (131,))
        g = path(adj, FIRST, LAST)
        assert sum(g.values()) == 78+2*r
        assert {k[1] for k in g}.isdisjoint({k[1] for k in work})
        # Test preparation leakage separately from order prediction.
        slot = (r, not joint and m >= 19)
        assert guides.setdefault(slot, g) == g
        if joint and sign == 0:
            left = span(adj, FORK, S["START"], S["U"], S["VEND"], S["X"], S["Y"], (5, 12, 1), END)
            right = span(adj, FORK, FIRST, LAST, (25, 12, 1), END)
            assert left >= t+u and right >= g
            meetings[n, m] = left-t-u, right-g
    assert comparisons == {(2, -1): 48, (2, 0): 16, (2, 1): 48, (1, -1): 16}
    for r in range(7):
        g = guides[r, False]
        if joint:
            solo = purchases(cases[f"solo/{r}"], True, 0)
            assert path(panels(chart, solo), FIRST, LAST) == g
        else:
            changed = guides[r, True]
            for a, b in ((g, changed), (changed, g)):
                assert sorted((k[1], k[3]) for k in (a-b).elements()) == [(92, 123), (123, 90)]
    if joint:
        assert len(meetings) == 16
        assert all(pair == meetings[10, 17] for pair in meetings.values())
        assert tuple(map(len, meetings[10, 17])) == (31, 3)
    return marks


def check():
    chart, *_ = Z["inputs"]()
    pool = B["load"](chart)
    reference = {}
    for (name, key), row in pool.items():
        if name == "refit":
            adj = panels(chart, row)
            reference[key] = path(adj, S["X"], S["Y"]), path(adj, S["U"], S["VEND"])
    for name, pin in PINS.items():
        cases = P["new_cases"](chart, name, pin)
        marks = signals(chart, cases, reference, name == "joint")
        for key in reference:
            n, m = map(int, key.split("/"))
            answer = read(chart[12], lambda r: marks[n, m, r])
            words = pool["refit", key]["cuts"]["135/2"]["prefix"]
            assert answer == S["reading"](chart, words) == n+m-27
        for key, row in cases.items():
            pool[name, key] = dict(row, grants=row["fill"]+row["grants"])
    assert len(pool) == 1096
    with (HERE / "peer_joint_lower.csv").open(newline="", encoding="ascii") as f:
        rows = csv.reader(f)
        assert next(rows) == ["archive", "case", "payer", "home", "receipt", "target", "delivery", "slope"]
        slopes = B["certificate"](chart, pool, rows, expected=63)
    B["limits"](chart, pool, slopes, D["earlier"](chart), extended=True)
    print("224 races, 32 controls, seven solo intervals. Independent offsets on 1096 releases.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    check()
