"""Test the radar ranges under unknown constant rates and origins of all three pilots."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE / "read.py"))


def tables(anchors, groups):
    # Columns: direct time d, F period, X period, F origin, X origin,
    # first outward and inward sends, second outward and inward sends, constant.
    expr, family = {}, {}
    for n, t in anchors.items():
        a = [0] * 10
        if n[0] % 10**6 == 788060:
            family[n] = 0
            a[9] = int(t)
        else:
            i = 2 if n[0] == 15 else 1
            family[n] = i
            a[i], a[i + 2] = int(t + Q(1, 2)), 1
        expr[n] = tuple(a)
    for i, group in enumerate(groups):
        for k, n in enumerate(group):
            assert n not in expr
            a = [0] * 10
            a[5 + 2 * i + k // 2] = 1
            a[0] = k % 2
            expr[n] = tuple(a)
            family[n] = 3 + 4 * i + k
    return expr, family


def constraints(graph, expr, family):
    # An ordered family is a single clock or one selected event. Its latest
    # preceding member implies the inequalities for every earlier member.
    rows = set()
    past = {}
    for n in TopologicalSorter(graph).static_order():
        labels = {}
        for p in graph[n]:
            for k, v in past[p].items():
                if k not in labels or v[1] > labels[k][1]:
                    labels[k] = v
        if n in expr:
            for early in labels.values():
                rows.add(
                    tuple(a - b for a, b in zip(expr[n], expr[early], strict=True))
                )
            labels[family[n]] = n
        past[n] = labels
    return sorted(rows)


def make_certificate(rows):
    import numpy as np
    from scipy.optimize import linprog

    mat = np.array(rows)
    objective = np.zeros(9)
    objective[0] = -1
    fit = linprog(objective, A_ub=-mat[:, :9], b_ub=mat[:, 9], bounds=(None, None))
    assert fit.success

    def ratio(x):
        return str(Q(float(x)).limit_denominator(1_000_000))

    return dict(
        boundary=[ratio(x) for x in fit.x],
        upper=[
            [i, ratio(-v)] for i, v in enumerate(fit.ineqlin.marginals) if v < -1e-8
        ],
    )


def inner_point(anchors, low, high, events):
    fixed = anchors.copy()
    for group in events:
        fixed.update(RADAR["choose"](group, low, high, Q(1, 4)))
    a, b = events
    return [
        Q(1, 4),
        Q(1),
        Q(1),
        Q(-1, 2),
        Q(-1, 2),
        fixed[a[0]],
        fixed[a[2]],
        fixed[b[0]],
        fixed[b[2]],
    ]


def verify(rows, certificate, interior, expr, graph):
    weak = list(map(Q, certificate["boundary"]))
    assert weak[0] == 1 and weak[1] > 0 and weak[2] > 0
    dual = [Q(0)] * 10
    for j, w in certificate["upper"]:
        price = Q(w)
        assert price > 0
        dual = [a + price * b for a, b in zip(dual, rows[j], strict=True)]
    assert dual == [-1, 0, 0, 0, 0, 0, 0, 0, 0, 1]

    # Endpoint one is a weak-order witness. Convex interpolation with a
    # strict interior point preserves *every* strict measured inequality.
    def value(row, coeff):
        return sum(x * y for x, y in zip(row, [*coeff, 1], strict=True) if x)

    assert all(value(row, weak) >= 0 and value(row, interior) > 0 for row in rows)
    halfway = [(u + v) / 2 for u, v in zip(interior, weak, strict=True)]
    assert halfway[0] == Q(5, 8)
    RADAR["FLIGHT"]["AFFINE"]["replay"](
        graph, {n: value(row, halfway) for n, row in expr.items()}
    )


def run(record=False):
    import json

    path = HERE / "pilot-fits.json"
    files = {} if record else json.loads(path.read_text())
    inputs = RADAR["read"]()[-1]
    for key, graph, anchors, low, high, events in inputs:
        expr, family = tables(anchors, events)
        rows = constraints(graph, expr, family)
        if record:
            files[key] = make_certificate(rows)
        verify(rows, files[key], inner_point(anchors, low, high, events), expr, graph)
    assert set(files) == {row[0] for row in inputs}
    if record:
        with path.open("x") as stream:
            json.dump(files, stream, sort_keys=True, separators=(",", ":"))
            stream.write("\n")
    print(
        "All 32 preparations separately admit exactly 0<d<1 K period with their own constant pilot rates and origins."
    )


if __name__ == "__main__":
    import sys

    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions; --record generates new exact certificates using SciPy."
        )
    run(bool(sys.argv[1:]))
