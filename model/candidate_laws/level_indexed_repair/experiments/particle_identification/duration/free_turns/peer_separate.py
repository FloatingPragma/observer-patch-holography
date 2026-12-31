"""Two disjoint return readers after separating their funding."""

from itertools import product
from pathlib import Path
from runpy import run_path
import sys

B = run_path(str(Path(__file__).with_name("peer_steps.py")))
Z, P, A, S, diff = (B[k] for k in ("Z", "P", "A", "S", "difference"))
PIN = "3b32cc055d6cf21e8c4d637424485dbf9da88f69a951942f93184d3477401b9f"
LEFT = {33, 52, 79, 110, 83, 147}
RIGHT = {48, 73, 50, 102, 137, 139}
X = (33, 52, 1), (79, 52, 1)
Y = (48, 73, 1), (102, 73, 1)
I, J = range(7, 11), (8, 9)


def before(chart, local, u, dest):
    """Report only the payers heard before paying the specified neighbour."""
    out, inc = chart[u]
    heard = []
    for op in bytes.fromhex(local[str(u)]):
        if op >= 3:
            heard.append(inc[op-3])
        elif out[op] == dest:
            return tuple(heard)
    raise ValueError(f"No payment to {dest} at {u}")


def left(chart, local):
    answers = before(chart, local, 79, 52)
    if answers == (52,):
        return 7
    assert answers == (52, 110)
    return {(79,): 8, (79, 83): 9, (79, 147, 83): 10}[before(chart, local, 110, 79)]


def right(chart, local):
    return {(73, 137): 8, (73, 139, 137): 9}[before(chart, local, 102, 73)]


def read(chart, books, sites, marks, detector):
    local = {str(h): books[str(h)] for h in sites if str(h) in books}
    answer = detector(chart, local)
    edges = B["histories"](chart, local, sites)
    path = S["span"](P["graph"](edges), *marks)
    assert path
    return answer, path


def timed(chart, books, i, j):
    a, x = read(chart, books, LEFT, X, left)
    b, y = read(chart, books, RIGHT, Y, right)
    assert (a, b) == (i, j)
    # The marks themselves look identical across the different settings.
    assert books["52"].startswith("030005") and books["73"].startswith("0301040205")
    return x, y


def calibration(chart, area, records):
    area = area - {3}
    first = {k: B["histories"](chart, row["books"], area)
             for k, row in records["67"].items()}
    extra = P["new_cases"](chart, "step", B["PINS"]["step"])
    shorter = B["shorter"](chart, area, extra)
    cal = A["Calibration"](*first.values(), *shorter.values())
    step = diff(Z["elapsed"](first["6/6/early"]), Z["elapsed"](first["5/5/early"]))
    return cal, step


def check():
    assert not LEFT & RIGHT
    chart, area, _, _, records, _ = Z["inputs"]()
    cal, step = calibration(chart, area, records)
    cases = P["new_cases"](chart, "separate", PIN)
    assert len(cases) == 22
    # Audit the existence of strict dates against every local order. Do not
    # use these full books or their circuits to set either instrument.
    for row in cases.values():
        Z["panel"](chart, row["books"], area - {3})
    a, b = timed(chart, records["67"]["7/8/early"]["books"], 7, 8)
    x, y = {}, {}
    grant = [[33, 111, 1]]
    pair = [[48, 139, 1], [14, 315, 1]]
    for i in I:
        row = cases[f"{i}/left"]
        assert row["grants"] == grant and not row["prefix"]
        label, x[i] = read(chart, row["books"], LEFT, X, left)
        assert label == i and cal.implies(diff(diff(x[i], a), step, i-7))
    for j in J:
        row = cases[f"{j}/right"]
        assert row["grants"] == pair and not row["prefix"]
        label, y[j] = read(chart, row["books"], RIGHT, Y, right)
        assert label == j and cal.implies(diff(diff(y[j], b), step, j-8))

    # No disjoint-book claim for calibration. It is the two readings on
    # each test flight that must agree with the separate purchases.
    omitted = {}
    for i, j in product(I, J):
        both = cases[f"{i}/{j}/both"]
        control = cases[f"{i}/{j}/omit"]
        assert not both["prefix"] and not control["prefix"]
        assert both["paid"] == control["paid"] and both["actions"] == control["actions"]
        assert both["grants"] == grant + pair and control["grants"] == grant + pair[:1]
        assert timed(chart, both["books"], i, j) == (x[i], y[j])
        for route, when in product(records.values(), Z["WHEN"]):
            trial = route[f"{i}/{j}/{when}"]["books"]
            assert timed(chart, trial, i, j) == (x[i], y[j])

        books = control["books"]
        assert read(chart, books, LEFT, X, left) == (i, x[i])
        label, path = read(chart, books, RIGHT, Y, right)
        assert label == j and books["73"].startswith("030105")
        assert omitted.setdefault(j, path) == path
        residual = diff(path, y[j])
        assert len(residual) == 2 and not cal.implies(residual)
        assert all(t[:2] == (137, 102) and t[3] == 73 for t in residual)
    assert not cal.implies(diff(diff(omitted[9], omitted[8]), step))

    # Dates at 52 and 73 are not forced to have the same baseline. The
    # incidence correction telescopes on any path and on every circuit.
    def witness(row, shift):
        def phase(p, u):
            return 2*chart[u][1].index(p) + shift*((p, u) == (79, 52))

        return sum(n*(16 + phase(t[1], t[3]) - phase(t[0], t[1])) for t, n in row.items())

    for shift in (0, 1):
        assert witness(step, shift) == 32
        for i in (8, 9):
            assert witness(x[i], shift) - witness(y[i], shift) == shift
    print("Both arms transfer on 64 earlier and 8 joint trials. Eight omissions lose one calibration.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
