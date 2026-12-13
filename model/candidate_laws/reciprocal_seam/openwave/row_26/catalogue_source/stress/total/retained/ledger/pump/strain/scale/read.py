"""Switch all twenty mean arrival times on the powered cut with the stocks matched."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import Matrix, eye, ones

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.interval import (
    read as hand,
)

HERE = Path(__file__).resolve().parent
pump = hand.pump
TAPS = {3: 21, 5: 12, 8: 17, 11: 24, 12: 56}
NEW = {
    1220: 5,
    1232: 5,
    1265: 5,
    1619: 5,
    1223: 1,
    1235: 1,
    1276: 1,
    1618: 1,
    1222: 1,
    1228: 1,
    1231: 1,
    1278: 1,
    1279: 1,
    1274: 1,
    1271: 1,
    1497: 1,
}


def launch(face, edges, C, stock):
    # One local closed tour of a colour and an upper single.
    darts = {}
    for (i, j), x in zip(edges, C[:, face], strict=True):
        if x:
            if x < 0:
                i, j = j, i
            darts[i] = j
    for u, v in darts.items():
        if abs(pump.r.swap_term(stock[u], stock[v]).flux) == 1:
            break
    else:
        raise ValueError(("no colour and upper", face, [(u, stock[u]) for u in darts]))
    walk = [u, v]
    while walk[-1] != u:
        walk.append(darts[walk[-1]])
        assert len(walk) <= len(darts) + 1
    assert len(walk) == len(darts) + 1
    route = list(zip(walk, walk[1:]))
    return route + route[-2:0:-1]


def grid(times):
    n = times.rows
    g = Matrix(
        n - 1,
        n - 1,
        lambda i, j: Q(
            times[0, i + 1] ** 2 + times[0, j + 1] ** 2 - times[i + 1, j + 1] ** 2, 2
        ),
    )
    return g


def run(full=False, *, six=False):
    taps = {**TAPS, 21: 40} if six else TAPS
    src, p, C, stock, cuts = hand.charts(full)
    _, _, A = pump.chart()
    owners = set(
        json.loads((pump.ledger.HERE / "readings.json").read_text())["cut"]["owners"]
    )
    edges = [(t[0] - pump.BASE, t[3] - pump.BASE) for t in p["taps"]]
    assert all(stock[k] == 4 for k in NEW)
    stock.update(NEW)
    if six:
        added = {1578: 5, 1589: 1, 1597: 1, 1599: 1}
        assert all(stock[k] == 4 for k in added)
        stock.update(added)
    assert stock[1240] == 4 and stock[1234] == 1
    stock[1240] = 1
    stock[1234] = 4
    assert sum(pump.r.CHARGE_THIRDS[x] for x in stock.values()) == 0
    hands = {i for group, z in cuts for k in group for i in edges[k]}
    for group, z in cuts:
        assert not any(C.T * Matrix(z))
        for k in group:
            i, j = edges[k]
            assert pump.r.swap_term(stock[i], stock[j]).flux == z[k]

    def execute(word):
        s = stock.copy()
        impulse = Matrix.zeros(len(edges), 1)
        for x, y in word:
            sw = pump.r.swap_term(s[x], s[y])
            s[x], s[y] = sw.left, sw.right
            direct = (x, y) in edges
            impulse[edges.index((x, y) if direct else (y, x))] += (
                sw.flux if direct else -sw.flux
            )
        return s, impulse

    basis, _ = pump.circuits(p, C, owners)
    for k, t in enumerate(src["circuits"]):
        for sign in [1, -1]:
            assert execute(
                [
                    (i - pump.BASE, j - pump.BASE)
                    for i, j in t["positive_exchanges"][::sign]
                ]
            ) == (stock, sign * basis[:, k])

    K = C * A.inv() * C.T
    oscillation = C[:, 0] - C[:, 1]
    assert K * oscillation == 6 * oscillation
    assert all(
        min(a, b) >= 0
        for k, (a, b) in enumerate(zip(p["left"], p["right"], strict=True))
        if C[k, 2] or C[k, 3]
    )
    terminals = {a for k in taps.values() for a in edges[k]}
    assert len(terminals) == 2 * len(taps) and not hands & terminals
    table = []
    for i, t in taps.items():
        contact = edges[t]
        word = launch(i, edges, C, stock)
        assert not ({k for e in word for k in e} & terminals) - set(contact)
        state, mark = execute([contact])
        assert abs(mark[t]) == 4 and C[t, 2] == 1 and C[t, i] == -1
        sign = int(mark[t] / 4)
        if execute(word)[1] != sign * C[:, i]:
            word = word[::-1]
        assert execute(word) == (stock, sign * C[:, i])
        after, shaped = execute(word + [contact])
        assert after == state and shaped == mark + sign * C[:, i]
        assert C[:, 2].dot(shaped) == 0
        assert oscillation.dot(mark) == oscillation.dot(shaped) == 0
        rows = []
        for j, r in taps.items():
            if i == j:
                continue
            assert C[:, i].dot(C[:, j]) == 0
            assert all(v[r] == 0 for v in (mark, shaped))
            assert -K[r, :].dot(mark) * sign / 9 == -Q(4, 171)
            assert K[r, :].dot(shaped) == 0
            # Unknown face columns add nonpositive terms at the second arrival.
            two = (K[r, :] * K * shaped)[0] * sign / 81
            assert two == Q(2, 1539) if i == 3 else two <= -Q(2, 1539)
            assert C[r, 2] == 1 and C[r, j] == -1
            rows.append([r, str(two)])
        table.append(
            dict(
                tap=t,
                endpoints=list(contact),
                turn=[list(e) for e in word],
                sign=sign,
                second_bounds=rows,
            )
        )
    values = []
    for h in (1, 2):
        times = h * (ones(len(taps)) - eye(len(taps)))
        g = grid(times)
        values.append(
            dict(
                delay=h,
                gram3=str(g[:3, :3].det()),
                volume_squared=str(g[:3, :3].det() / 36),
                gram4=str(g[:4, :4].det()),
            )
        )
    if six:
        assert table[-1]["second_bounds"] == [[k, "-8/1539"] for k in TAPS.values()]
        assert all(len(t["second_bounds"]) == 5 for t in table)
        for i, v in enumerate(values, 1):
            v["gram5"] = str(grid(i * (ones(6) - eye(6))).det())
    return dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        stations=table,
        direct="-4/171",
        clock_rates=[str(-Q(len(z), 108)) for z, _ in cuts],
        simplex=values,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--six", action="store_true")
    args = parser.parse_args()
    result = run(args.full, six=args.six)
    if args.verify:
        assert result == json.loads(
            (HERE / ("six.json" if args.six else "readings.json")).read_text()
        )
        print("Verified all ordered arrival comparisons and simplex tests.")
    else:
        print(json.dumps(result, indent=2))
