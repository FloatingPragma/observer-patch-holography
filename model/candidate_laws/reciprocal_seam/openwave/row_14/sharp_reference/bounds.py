"""Price intervals from the sharp launches, measured gradients and local cuts."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS, swap_term
from ...row_04.equal_visit import acquire
from ...row_13.sharp_floor.source import prepare
from ...row_13.sharp_floor.positive import protect

HERE = Path(__file__).resolve().parent
UNIT = 10**12
# Exploratory active sets. No trust in a numerical optimizer is needed.
ACTIVE = [
    [49, 73],
    [31, 35, 44, 52, 53, 66, 67, 73],
    [14, 40, 55, 66, 74],
    [10, 13, 36, 43, 54, 66],
    [11, 41, 57, 79],
]


def report(x):
    return int(round(F(x) * UNIT))


def fraction_column(sol):
    den = int(sp.ilcm(*(v.q for v in sol)))
    return np.array([int(v * den) for v in sol], object), den


def bounds(K, scale, distance, radius):
    """K is the Gram matrix of the 80 balanced contrasts, scaled by scale."""
    shell = np.flatnonzero(distance == radius).tolist()
    outside = np.flatnonzero(distance >= radius).tolist()
    active = ACTIVE[radius - 1]
    n, m = len(shell), len(active)
    G = sp.Matrix(K[np.ix_(shell, shell)])
    H = sp.Matrix(K[np.ix_(shell, active)])
    rows = [
        [2 * G, H, sp.ones(n, 1), sp.zeros(n, 1)],
        [2 * H.T, sp.zeros(m), sp.zeros(m, 1), sp.ones(m, 1)],
        [sp.ones(1, n), sp.zeros(1, m + 2)],
        [sp.zeros(1, n), sp.ones(1, m), sp.zeros(1, 2)],
    ]
    sysmat = sp.Matrix.vstack(*(sp.Matrix.hstack(*row) for row in rows))
    rhs = sp.Matrix([0] * n + [K[i, i] for i in active] + [1, 1])
    sol = sysmat.inv(method="DM") * rhs
    mix, d = fraction_column(sol[: n + m])
    weights, alpha = mix[:n], mix[n:]
    assert min(mix) > 0 and sum(weights) == sum(alpha) == d
    linear = K[:, shell] @ weights
    squared = linear[shell] @ weights
    gradient = 2 * linear + K[:, active] @ alpha
    assert all(gradient[i] == min(gradient[outside]) for i in shell)
    diff = squared - 2 * d * linear + d * d * K.diagonal()
    assert min(diff) >= 0
    assert all(diff[i] == min(diff) for i in active)
    work = F(squared, 18 * d * d * scale)
    k = -F(min(diff), 54 * d * d * scale)
    low = work + k
    assert (low > F(1, 3)) == (radius >= 4)
    # Attainability including every elementary sign.
    assert all(F(v, 162 * d * d * scale) + k / 3 >= 0 for v in diff)
    assert all(F(v, 18 * d * d * scale) - k >= 0 for v in diff)
    hi_station = max(outside, key=lambda i: K[i, i])
    high = F(K[hi_station, hi_station], 18 * scale)
    assert high > F(1, 3)

    # Drop convexity entirely. For fixed k=0 or positivity at 34 alone,
    # impose just unit sum and the actual divergence inside the shell.
    def signed_minimum(site):
        rhs = sp.zeros(n + 1, 1)
        rhs[-1] = 1
        if site is not None:
            rhs[:n, 0] = -sp.Matrix(K[shell, site])
        M = (2 * G).row_join(sp.ones(n, 1)).col_join(sp.ones(1, n + 1))
        M[n, n] = 0
        v, b = fraction_column((M.inv(method="DM") * rhs)[:n])
        t = K[:, shell] @ v
        score = F(t[shell] @ v, 18 * b * b * scale)
        grad = 2 * t
        if site is not None:
            grad += b * K[:, site]
            score -= F(
                t[shell] @ v - 2 * b * t[site] + b * b * K[site, site],
                54 * b * b * scale,
            )
        assert len(set(grad[outside])) == 1 and sum(v) == b
        return score

    field = signed_minimum(None)
    one = signed_minimum(34)
    assert field > F(1, 3) and (one > F(1, 3)) == (radius >= 4)
    return dict(
        radius=radius,
        outside=len(outside),
        shell=shell,
        weights=[report(F(v, d)) for v in weights],
        active=active,
        multipliers=[report(F(v, d)) for v in alpha],
        field_only_min=report(field),
        one_colour_min=report(one),
        minimum=report(low),
        maximum=report(high),
        minimum_field_term=report(work),
        minimum_offset=report(k),
        maximum_station=hi_station,
        signed_minimum_too=len(set(gradient[outside])) == 1,
    )


def pulses(t, g, D, response, den, labels, core):
    """Read each incident electric mean from a restored work pulse."""
    q = np.array([CHARGE_THIRDS[i] for i in labels], object)
    E = q @ response
    observed = np.zeros(len(E), object)
    steps = []
    for j, (i, h) in enumerate(t.seams):
        if not core.intersection({i, h}):
            continue
        x, e = labels.copy(), E.copy()

        def book(a, b):
            term = swap_term(int(x[a]), int(x[b]))
            k = t.seams.index((min(a, b), max(a, b)))
            e[k] += (1 if a < b else -1) * term.flux * den
            x[a], x[b] = term.left, term.right
            return term.flux

        equal = q[i] == q[h]
        if equal:
            assert (i, h) == (34, 68)
            book(34, 73)
        before = e @ e
        delta = book(i, h)
        assert delta != 0
        bill = e @ e - before
        shift = F(int(bill - (den * delta) ** 2), 2 * den * delta)
        assert shift == E[j]
        observed[j] = int(shift)
        steps.append([i, h, int(delta), report(F(int(bill), 18 * den**2))])
        book(i, h)
        if equal:
            book(34, 73)
        assert np.array_equal(x, labels) and np.array_equal(e, E)
    assert all((D @ observed)[i] == den * q[i] for i in core)

    def shells(i):
        radii = nx.single_source_shortest_path_length(g, i)
        return [
            int(sum((D @ observed)[k] for k in core if radii[k] == j) // den)
            for j in range(1 + max(radii[k] for k in core))
        ]

    def rank(i):
        d = nx.single_source_shortest_path_length(g, i)
        return sum(d[k] for k in core)

    anchor = min((i for i in core if labels[i] == 4), key=rank)
    median = min(core, key=rank)
    assert all(rank(i) > rank(median) for i in core if i != median)
    assert all(rank(i) > rank(anchor) for i in core if labels[i] == 4 and i != anchor)
    return dict(
        upper=anchor,
        upper_shells=shells(anchor),
        median=median,
        median_shells=shells(median),
        bills=steps,
    )


def run(mounted=False):
    t, c, _, div, _, digest = acquire.chart(1, mounted)
    g = nx.Graph(t.seams)
    D = div.toarray().astype(int).astype(object)
    C = c.toarray().astype(int).astype(object)
    assert list(t.owners) == list(range(80)) and len(t.seams) == 105
    meter = protect.Meter(g)
    den = int(meter.den)
    response = meter.exact @ D
    data = {}
    for name, module in [("N", prepare), ("P", protect)]:
        path = module.HERE / "result.json"
        given = json.loads(path.read_bytes())
        assert given["manifest_sha256"] == acquire.PINS[0]
        assert given["archive_sha256"] == digest
        assert given["groups"] == list(map(list, module.GROUPS))
        data[name] = sha256(path.read_bytes()).hexdigest()
    assert prepare.run() == json.loads((prepare.HERE / "result.json").read_bytes())
    assert protect.run() == json.loads((protect.HERE / "result.json").read_bytes())
    x = np.zeros(80, object)
    x[list(protect.TIPS)] = 1
    x[71] = -3
    q = x.copy()
    q[39] = -3
    release = q @ response
    assert (release @ C == 0).all()
    levels = np.array(
        [min(nx.shortest_path_length(g, i, j) for j in protect.CORE) for i in range(80)]
    )
    assert levels[39] == 5
    labels = np.zeros(80, int)
    labels[list(protect.TIPS)] = 1
    labels[[30, 49]] = 4
    labels[[39, 71]] = 5
    assert [CHARGE_THIRDS[v] for v in labels] == q.tolist()

    def transpose(i, j):
        swaps = list(pairwise(min(nx.all_shortest_paths(g, i, j))))
        bookings = swaps + list(reversed(swaps[:-1]))
        E, stocks = release.copy(), labels.copy()
        for u, v in bookings:
            term = swap_term(int(stocks[u]), int(stocks[v]))
            stocks[u], stocks[v] = term.left, term.right
            edge = t.seams.index((min(u, v), max(u, v)))
            E[edge] += (1 if u < v else -1) * term.flux * den
        check = labels.copy()
        check[i], check[j] = check[j], check[i]
        assert np.array_equal(check, stocks)
        sums = D @ E
        assert sums.tolist() == [CHARGE_THIRDS[v] * den for v in stocks]
        projected = (sums // den) @ response
        assert np.all(projected @ C == 0)
        return projected, E, len(bookings)

    # 79 charge transfers. Use vacant 38 to compare the two lower positions.
    neutral = np.zeros(80, int)
    neutral[list(prepare.TIPS)] = 1
    neutral[[0, 9]] = 5
    neutral[[8, 38]] = 4
    reports = dict(
        neutral=pulses(t, g, D, response, den, neutral, prepare.CORE),
        positive=pulses(t, g, D, response, den, labels, protect.CORE),
    )
    records = {}
    bank = np.zeros((80, 105), object)
    lengths = []
    for i in range(80):
        if i == 39:
            bank[i] = release
        elif i != 71:
            grad, raw, n = transpose(39, i)
            a = 3 + q[i]
            assert np.all((grad - release) % a == 0)
            bank[i] = release + 3 * ((grad - release) // a)
            lengths.append(n)
            if i in (34, 35, 38):
                records[str(i)] = dict(
                    steps=n,
                    whole=report(F(raw @ raw, 18 * den**2)),
                    stationary=report(F(grad @ grad, 18 * den**2)),
                )
    grad, _, n = transpose(71, 38)
    bank[71] = bank[38] - (grad - release)
    lengths.append(n)
    assert np.array_equal(bank @ D.T, den * (x[None, :] - 3 * np.eye(80, dtype=object)))
    assert np.all(bank @ C == 0)
    gram = bank @ bank.T
    assert 25 * max(gram.diagonal()) < 1024 * den**2
    # A held pulse at the first sharp exit, independent of every calibration route.
    drop = F(gram[39, 35] - gram[39, 34], 3 * den**2)
    prediction = (1 - 2 * drop) / 18
    _, changed, n = transpose(34, 35)
    assert n == 1 and prediction == F(
        changed @ changed - release @ release, 18 * den**2
    )
    assert F(8, 1000) < prediction < F(9, 1000)
    table = [bounds(gram, den**2, levels, r) for r in range(1, 6)]
    signed = table[-1]["minimum_field_term"]
    assert signed < 2 * UNIT // 3
    assert F(int(gram[39, 39]), 18 * den**2) > F(1, 3)
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=digest,
        source_sha256=data,
        unit=UNIT,
        neutral="1/3",
        positive_with_probe=report(F(release @ release, 18 * den**2)),
        calibration_transfers=len(lengths),
        total_bookings=sum(lengths),
        selected=records,
        held=dict(contact=[34, 35], drop=report(drop), price=report(prediction)),
        profiles=reports,
        load_control=dict(
            price_per_load=1,
            reference_radius=5,
            no_offset_gap=signed - report(F(1, 3)),
            shifted_offset="-1/3",
            shifted_gap=signed - report(F(2, 3)),
        ),
        references=table,
    )


if __name__ == "__main__":
    result = run("--archive" in sys.argv)
    p = HERE / "result.json"
    if "--write" in sys.argv:
        p.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(p.read_bytes()) == result
    print(
        [
            (k["radius"], k["minimum"] / UNIT, k["maximum"] / UNIT)
            for k in result["references"]
        ]
    )
