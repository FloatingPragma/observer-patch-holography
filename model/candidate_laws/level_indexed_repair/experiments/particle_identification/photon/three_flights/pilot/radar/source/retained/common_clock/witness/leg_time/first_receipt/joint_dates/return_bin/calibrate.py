"""Fit pilot phases and door/receipt waiting times using the specified training rows."""

from collections import Counter
from runpy import run_path
from fractions import Fraction as Q
from pathlib import Path
import sys
import json
import numpy as np
from scipy.optimize import linprog


def inequalities(row, guide):
    key, seq, pred, receivers, legs = row
    pins = {}
    path = set(receivers)
    for u, marks in receivers.items():
        (p,) = set(guide["RELAY"]["P"]["peers"](u)) - path
        for n, i in enumerate(marks, 1):
            pins[u, i] = Counter({("pilot", u, p): 1}), Q(n), Q(n)
    coeff = Counter({("launch", key): 1})
    lo = hi = Q(0)
    for j, (issue, rec, (near, far)) in enumerate(legs):
        pins[issue] = coeff.copy(), lo, hi
        lo += near / 200
        hi += far / 200
        pins[rec] = coeff.copy(), lo, hi
        if j + 1 == len(legs):
            continue
        u = rec[0]
        after = legs[j + 1][0][1]
        n = sum(rec[1] < i < after for i in receivers[u])
        dest = legs[j + 1][1][0]
        doors = guide["RELAY"]["P"]["peers"](u)
        w = ("wait", doors.index(issue[0]), doors.index(dest), n)
        coeff[w] += 1
    latest = {}
    eq = {}
    for event in seq:
        previous = set().union(*(latest[p] for p in pred[event]))
        if event in pins:
            c, lo, hi = pins[event]
            for old in previous:
                d, olo, ohi = pins[old]
                expr = d.copy()
                expr.subtract(c)
                z = tuple(sorted((a, n) for a, n in expr.items() if n))
                rhs = lo - ohi
                if rhs < eq.get(z, Q(10**9)):
                    eq[z] = rhs
            latest[event] = {event}
        else:
            latest[event] = previous
    return eq


def solve(training_rows, margin=0.001):
    eq = {}
    for constraints in training_rows:
        for left, cap in constraints.items():
            if left not in eq or eq[left] > cap:
                eq[left] = cap
    names = sorted({name for left in eq for name, _ in left})
    columns = {name: i for i, name in enumerate(names)}
    waits = [i for i, p in enumerate(names) if p[0] == "wait"]
    pilots = [i for i, p in enumerate(names) if p[0] == "pilot"]
    total = len(names)
    nw = len(waits)
    npil = len(pilots)
    # Weighted absolute deviations select one feasible table.
    # Fix time origin by minimizing the sum of absolute pilot phases.
    A = np.zeros((len(eq) + 2 * (nw + npil), total + nw + npil))
    for row, (coefficients, _) in enumerate(eq.items()):
        for name, coefficient in coefficients:
            A[row, columns[name]] = coefficient
    b = [float(cap) - margin for cap in eq.values()]
    for j, i in enumerate(waits + pilots):
        middle = 0.49 if j < nw else 0.0
        for s in (1, -1):
            a = len(b)
            A[a, i] = s
            A[a, total + j] = -1
            b.append(s * middle)
    obj = [0.0] * total + [1.0] * nw + [0.001] * npil
    res = linprog(
        obj,
        A_ub=A,
        b_ub=b,
        bounds=[(None, None)] * total + [(0, None)] * (nw + npil),
        method="highs",
    )
    assert res.success
    return {n: Q(round(float(v) * 10**6), 10**6) for n, v in zip(names, res.x)}


def data(params):
    return {
        "wait": {
            "/".join(map(str, p[1:])): str(v)
            for p, v in params.items()
            if p[0] == "wait"
        },
        "phase": {
            "/".join(map(str, p[1:])): str(v)
            for p, v in params.items()
            if p[0] == "pilot"
        },
    }


def main(guide, out):
    rows = list(guide["archive"]())
    constraints = {row[0]: inequalities(row, guide) for row in rows}

    def family(k):
        sense, chart, _, exit_site = k.split("/")
        return f"{sense}_{chart}_{exit_site}"

    out.mkdir(exist_ok=True)

    def save(key, keys):
        pars = solve([constraints[k] for k in keys])
        table = data(pars)
        assert len(table["wait"]) == 12 and len(table["phase"]) == 61
        (out / (key + ".json")).write_text(
            json.dumps(table, sort_keys=True, indent=2) + "\n"
        )

    save("all", list(constraints))
    for f in sorted({family(row[0]) for row in rows}):
        keys = [k for k in constraints if family(k) != f]
        assert len(keys) == 14
        save(f, keys)


if __name__ == "__main__":
    main(run_path(sys.argv[1]), Path(sys.argv[2]))
