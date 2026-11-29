"""Grounded Green predictions and complete path counts, using only recorded inputs."""

from collections import deque
from fractions import Fraction


def graph_distances(graph, start):
    depth = {start: 0}
    pending = deque([start])
    while pending:
        a = pending.popleft()
        for b in graph[a]:
            if b not in depth:
                depth[b] = 1 + depth[a]
                pending.append(b)
    return depth


def grounded(graph, depth, radius, x, w, shut):
    """Fraction-free elimination for both ordinary point sources on the same chart."""
    interior = sorted(p for p, r in depth.items() if r < radius)
    rim = sorted(p for p, r in depth.items() if r == radius)
    ids = {v: i for i, v in enumerate(interior)}
    n = len(ids)
    a = [[0] * (n + 2) for _ in interior]
    for p, i in ids.items():
        for q in graph[p]:
            if shut and {p, q} == {x, w}:
                continue
            a[i][i] += 1
            if q in ids:
                a[i][ids[q]] -= 1
        a[i][n:] = [int(p == w), int(p == x)]
    previous = 1
    for i in range(n - 1):
        pivot = a[i][i]
        assert pivot > 0
        for j in range(i + 1, n):
            f = a[j][i]
            for h in range(i + 1, n + 2):
                value, rem = divmod(pivot * a[j][h] - f * a[i][h], previous)
                assert rem == 0
                a[j][h] = value
            a[j][i] = 0
        previous = pivot
    assert a[-1][n - 1] > 0
    answers = []
    for k in (n, n + 1):
        values = [Fraction(0)] * n
        for i in reversed(range(n)):
            rhs = a[i][k] - sum(a[i][j] * values[j] for j in range(i + 1, n))
            values[i] = Fraction(rhs, a[i][i])
        potential = dict(zip(interior, values, strict=True))
        exits = [sum((potential.get(q, 0) for q in graph[p]), Fraction(0)) for p in rim]
        assert min(values) >= 0 and min(exits) >= 0 and sum(exits) == 1
        answers.append((potential, exits))
    return rim, answers


def mul(a, b):
    values = [x * y for x in a for y in b]
    return [min(values), max(values)]


def sub(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def frequency(count, n, error):
    assert type(count) is int and 0 <= count <= n
    return [max(0, count / n - error), min(1, count / n + error)]


def contains(interval, v):
    assert interval[0] <= v <= interval[1], (interval, float(v))


def intersect(a, b):
    v = [max(a[0], b[0]), min(a[1], b[1])]
    assert v[0] <= v[1], (a, b)
    return v


def controls(bank, shape, n, e, gw, gx, x, w):
    assert bank["rim"] == shape
    measured = {}
    exit_rows = {}
    for tag, g, site, other in (("w", gw, w, x), ("x", gx, x, w)):
        races = bank["launch"][tag]
        for run in races.values():
            assert len(run["rim"]) == len(shape) and all(
                type(i) is int and i >= 0 for i in run["rim"]
            )
            assert sum(run["rim"]) + run["early"] == n
        assert races["exit"]["early"] == 0
        exit_rows[tag] = races["exit"]["rim"]
        for count, prob in zip(exit_rows[tag], g[1], strict=True):
            contains(frequency(count, n, e), prob)
        esc = frequency(n - races["return"]["early"], n, e)
        contains(esc, 1 / (6 * g[0][site]))
        cross = frequency(races["cross"]["early"], n, e)
        other_green = gx if tag == "w" else gw
        contains(cross, g[0][other] / other_green[0][other])
        measured[tag] = ([1 / (6 * esc[1]), 1 / (6 * esc[0])], cross)
    ww, pwx = measured["w"]
    xx, pxw = measured["x"]
    cross = intersect(mul(ww, pxw), mul(xx, pwx))
    denominator = [1 - ww[1] - xx[1] + 2 * cross[0], 1 - ww[0] - xx[0] + 2 * cross[1]]
    assert denominator[0] > 0
    scale = mul(sub(ww, cross), [1 / denominator[1], 1 / denominator[0]])
    return scale, exit_rows


def panels(records, n, r, shape, check_assignment):
    ends = {}
    membership = set()
    delivered = {}
    for setting, stock in records["enrolled"].items():
        check_assignment(stock, setting.removeprefix("control/"), n)
        delivered[setting] = sum(col[0] + col[2] for col in stock)
        ends[setting] = [0] * len(shape)
    for batch in records["batches"]:
        assert batch["rim"] == shape and batch["appointments"] > 0
        for key, row, out, inc in zip(
            batch["groups"],
            batch["exits"],
            batch["outward"],
            batch["inward"],
            strict=True,
        ):
            name, word, col = key
            assert tuple(key) not in membership and col in (0, 2)
            membership.add(tuple(key))
            assert batch["shut"] == bool(word // 2 and not name.startswith("control/"))
            expected = records["enrolled"][name][word][col]
            assert expected > 0 and sum(row) == expected and len(row) == len(shape)
            assert len(out) == len(inc) == r
            assert all(type(v) is int and v >= 0 for v in [*row, *out, *inc])
            assert all(a - b == expected for a, b in zip(out, inc, strict=True))
            ends[name] = [a + b for a, b in zip(ends[name], row, strict=True)]
    assert all(sum(v) == delivered[k] for k, v in ends.items())
    return ends


def reduce_passages(clocks, raw, ordinary, cal, check_assignment):
    n = raw["starts"]
    m = ordinary["starts"]
    err = cal.radius(n)
    em = cal.radius(m)
    assert n == m == 2**34 and raw["seed"] == 69134819 and ordinary["seed"] == 2170395
    assert raw["pulse_leakage_norm"] < 2e-12 and set(raw["charts"]) == set(
        ordinary["boards"]
    ) == {"20", "80"}
    results = {}
    for board, records in raw["charts"].items():
        chart = clocks["boards"][board + "_8"]
        x, w = chart["edge"]
        graph = [set() for _ in range(chart["ports"])]
        for a, b in chart["seams"]:
            graph[a].add(b)
            graph[b].add(a)
        depth = graph_distances(graph, w)
        dx = graph_distances(graph, x)
        src = chart["sources"]
        size = clocks["starts"]
        es = cal.radius(size)
        odds = sub(
            frequency(sum(src["linked/sparse"]["stock"][3]), size, es),
            frequency(sum(src["linked/dense"]["stock"][3]), size, es),
        )
        radii = {}
        assert set(records) == {"2", "4", "6"}
        for label, banks in records.items():
            r = int(label)
            rim, (gw, gx) = grounded(graph, depth, r, x, w, False)
            rim2, (sealed, _) = grounded(graph, depth, r, x, w, True)
            assert rim2 == rim
            # Closing one undirected edge subtracts b b^T from the grounded matrix.
            c = sealed[0][w] - sealed[0][x]
            resistance = gw[0][w] + gx[0][x] - 2 * gw[0][x]
            assert c > 0 and c * (1 - resistance) == gw[0][w] - gw[0][x]
            for p in gw[0]:
                assert sealed[0][p] - gw[0][p] == c * (gw[0][p] - gx[0][p])
            assert all(
                u - o == c * (o - v)
                for u, o, v in zip(sealed[1], gw[1], gx[1], strict=True)
            )
            scale, exit_rows = controls(
                ordinary["boards"][board][label], rim, m, em, gw, gx, x, w
            )
            contains(scale, c)
            ends = panels(banks, n, r, rim, check_assignment)
            groups = {str(p): [i] for i, p in enumerate(rim)}
            groups.update(
                {
                    name: [
                        i
                        for i, p in enumerate(rim)
                        if (dx[p] > depth[p]) - (dx[p] < depth[p]) == v
                    ]
                    for v, name in ((-1, "towards_x"), (0, "tie"), (1, "towards_w"))
                }
            )
            groups["all"] = list(range(len(rim)))
            readings = {}
            for name, idx in groups.items():

                def count(v):
                    return sum(v[i] for i in idx)

                def change(s):
                    return sub(
                        frequency(count(ends[s + "/sparse"]), n, err),
                        frequency(count(ends[s + "/dense"]), n, err),
                    )

                baseline = sub(
                    frequency(count(exit_rows["w"]), m, em),
                    frequency(count(exit_rows["x"]), m, em),
                )
                prediction = mul(mul(odds, scale), baseline)
                exact = (
                    Fraction(51, 1024)
                    * c
                    * sum((gw[1][i] - gx[1][i] for i in idx), Fraction(0))
                )
                linked = change("linked")
                contains(prediction, exact)
                contains(linked, exact)
                intersect(prediction, linked)
                contains(change("inverted"), -exact)
                contains(change("independent"), 0)
                contains(change("control/linked"), 0)
                contains(
                    frequency(count(ends["ordinary"]), n, err),
                    sum(gw[1][i] for i in idx),
                )
                readings[name] = dict(
                    exact=float(exact), ordinary_forecast=prediction, observed=linked
                )
            assert (
                readings["all"]["exact"] == 0
                and sum(ends["ordinary"]) == n
                and sum(ends["blank"]) == 0
            )
            radii[label] = dict(
                receivers=len(rim),
                rank_one_scale=scale,
                exact_scale=float(c),
                angular_and_total={
                    k: readings[k] for k in ("towards_x", "tie", "towards_w", "all")
                },
                checked_terminal_addresses=len(rim),
            )
        results[board] = radii
    return results
