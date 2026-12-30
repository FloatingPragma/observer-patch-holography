"""Predict a signed two-clock difference from four independently surveyed ranges."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parents[1]
R = run_path(str(CLOCK / "read.py"))
LAB = R["LAB"]


def enrolled(level):
    row, chart, sites = LAB["panel"](level)
    columns = LAB["load"](CLOCK / "columns.json.gz")[str(level)]
    checks = {
        s: R["certificate"](chart, row["sink"], s, columns[str(s)]) for s in sites
    }
    values = {
        s: {v: Q(x, checks[s][1]) for v, x in checks[s][0].items()} for s in sites
    }
    for a, b in combinations(sites, 2):
        assert values[a][b] == values[b][a]
    return row, chart, sites, checks, values


def difference_bound(checks, a, b):
    _, scale_a, da, _ = checks[a]
    _, scale_b, db, _ = checks[b]
    return sum(
        max(abs(Q(x, scale_a) - Q(y, scale_b)) for x, y in zip(row, db[h], strict=True))
        for h, row in da.items()
    )


def crossed(square, p, q, y, z):
    return Q(3, 2) * (square(p, z) + square(q, y) - square(p, y) - square(q, z))


def analyze(level):
    row, chart, sites, checks, u = enrolled(level)
    p, q = sites[2:4]
    clocks = [s for s in sites if s not in (p, q)]
    # This earlier ruler calibration starts with the extra resident in place.
    # It contains none of the later shutter measurements.
    m = 384
    old = LAB["load"](CLOCK / "held.json.gz")[str(level)]
    purchases = {s: old["shots"][f"{s}/{m}"]["direct"] for s in sites}
    assert old["opening"]["direct"]["bid"] and all(t["bid"] for t in purchases.values())

    def issue(s, r):
        return sum(R["counts"](purchases[s]["pages"], r)[:3])

    def measured_square(a, b):
        return Q(issue(a, a) + issue(b, b) - issue(a, b) - issue(b, a), 3 * m)

    def limit_square(a, b):
        return (u[a][a] + u[b][b] - 2 * u[a][b]) / 3

    independent = LAB["load"](HERE / "books.json.gz")[str(level)]
    assert independent["emitter"] not in sites
    assert set(independent["cases"]) == {
        f"{home}/{w}" for home in (p, q) for w in (128, 512)
    }
    for w in (128, 512):
        case = {s: independent["cases"][f"{s}/{w}"] for s in (p, q)}
        measured, phase = {}, {}
        for s, book in case.items():
            tickets = book["triggers"]
            assert len(tickets) == w
            assert bytes(t[2] for t in tickets) == bytes.fromhex(book["held"][str(s)])
            assert [t[1] for t in tickets] == list(
                range(row["opening"][str(s)][1] + 1, row["opening"][str(s)][1] + w + 1)
            )
            assert all(3 <= t[2] % 8 < 6 for t in tickets)
            assert all(a[0] < b[0] for a, b in zip(tickets, tickets[1:]))
            full, held = (
                R["DOORS"](survey, chart, row["sink"]) for survey in book["directions"]
            )
            for y in clocks:
                normal, short, refund, sham = (
                    R["counts"](book[k], y) for k in ("full", "held", "refund", "sham")
                )
                assert normal == sham
                assert (
                    tuple(f - k for f, k in zip(normal, short, strict=True)) == refund
                )
                measured[s, y] = sum(refund[3:])
                phase[s, y] = Q(R["remainder"](checks[y][2], held, full), checks[y][1])
        sign_issued = sign_in_limit = 0
        best = []
        for y, z in combinations(clocks, 2):
            observed = measured[p, y] - measured[q, y] - measured[p, z] + measured[q, z]
            rotor = phase[p, y] - phase[q, y] - phase[p, z] + phase[q, z]
            bound = difference_bound(checks, y, z)
            pre = crossed(measured_square, p, q, y, z)
            ideal = crossed(limit_square, p, q, y, z)
            assert ideal == u[y][p] - u[y][q] - u[z][p] + u[z][q]
            assert crossed(measured_square, p, q, z, y) == -pre
            # Two independent signed purchases on each side of the reciprocal
            # ruler, each with at most one partial three-door turn per home.
            ruler_error = (bound + difference_bound(checks, p, q)) / m
            assert abs(ideal - pre) <= ruler_error and abs(rotor) <= 2 * bound
            assert observed == w * ideal + rotor
            lo = ceil(w * (pre - ruler_error) - 2 * bound)
            hi = floor(w * (pre + ruler_error) + 2 * bound)
            assert lo <= observed <= hi
            if lo > 0 or hi < 0:
                sign_issued += 1
            if ceil(w * ideal - 2 * bound) > 0 or floor(w * ideal + 2 * bound) < 0:
                sign_in_limit += 1
            best.append(
                (abs(w * pre) / (w * ruler_error + 2 * bound), y, z, lo, hi, observed)
            )
        _, y, z, lo, hi, observed = max(best)
        print(
            "Level",
            level,
            "emitter",
            independent["emitter"],
            "capture",
            w,
            "last admissions",
            [case[s]["triggers"][-1][0] for s in (p, q)],
            "guaranteed signs purchased/limit",
            sign_issued,
            sign_in_limit,
            "of 10; strongest survey",
            y,
            z,
            [lo, hi],
            "read",
            observed,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        analyze(level)
