"""Compare the actual seven pulse words with the local current and pickup."""

from fractions import Fraction as Q
import json

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump import (
    read as m,
)


def test_payments():
    result = m.run()
    assert result == json.loads((m.HERE / "readings.json").read_text())
    for trial in result["paths"]:
        assert [j["seam_assignment"] for j in trial["current"]] == [
            "-6859/4",
            "9747/4",
            "0",
        ]
        assert [j["inward"] for j in trial["current"]] == ["0", "722", "0"]
    assert [
        (c["inside_to_field"], c["outside_to_field"], c["field"])
        for c in result["controls"]
    ] == [
        ("722", "0", "722"),
        ("1444", "-722", "722"),
        ("-722", "722", "0"),
        ("0", "0", "0"),
    ]
    assert Q(result["survey"]["tail_upper"]) < Q(1, 100)


def test_replay_only_the_exchanges_and_the_free_step():
    # Recover all four impulse groups directly from signed exchanges.
    # Neither the 722 target nor the stencil enters the calculation.
    p, C, A = m.chart()
    result = json.loads((m.HERE / "readings.json").read_text())
    stock = {k: 4 for t in p["taps"] for k in (t[0], t[3])}
    stock.update({k: 1 for k in m.r.MATCHED[2]})
    stock.update({m.BASE + i: 1 for i in (1360, 1361, 1362)})
    stock.update({m.r.A: 6, m.r.B: 0, m.BASE + 1363: 5})
    start = stock.copy()
    edges = [(t[0], t[3]) for t in p["taps"]]
    mask = set(
        json.loads((m.ledger.HERE / "readings.json").read_text())["cut"]["owners"]
    )
    for ticket in result["paths"]:
        e = [Q(0) for _ in edges]
        f = [Q(0) for _ in p["ids"]]
        prices = {True: Q(0), False: Q(0)}
        for row in ticket["history"]:
            if row["t"]:
                e, f = m.step(p, e, f)
            b = [v * 6 / n for v, n in zip(f, p["corners"], strict=True)]
            for n, word in zip(row["repetitions"], result["circuits"], strict=True):
                pulse = {}
                for u, v in word["positive_exchanges"][:: 1 if n >= 0 else -1]:
                    a, c = stock[u], stock[v]
                    stock[u], stock[v] = c, a
                    charge = m.r.CHARGE_THIRDS[c] - m.r.CHARGE_THIRDS[a]
                    if (u, v) not in edges:
                        u, v, charge = v, u, -charge
                    j = edges.index((u, v))
                    pulse[j] = pulse.get(j, 0) + charge
                assert stock == start
                for j, dq in pulse.items():
                    x, y = p["left"][j], p["right"][j]
                    delta = abs(n) * dq
                    prices[edges[j][0] in mask] += (
                        delta
                        * (2 * e[j] + delta - (b[x] - (b[y] if y >= 0 else 0)) / 3)
                        / 36
                    )
                    e[j] += delta
            assert prices == {
                True: Q(row["inside_to_field"]),
                False: Q(row["outside_to_field"]),
            }
        for _ in range(16):
            assert all(
                not z or set(pair) <= mask for z, pair in zip(e, edges, strict=True)
            )
            assert all(i in (0, 1) or not z for i, z in enumerate(f))
            assert (
                sum(a * a for a in e)
                + sum(v * v for v in f)
                - sum(
                    z * (f[i] - (f[j] if j >= 0 else 0)) / 3
                    for z, i, j in zip(e, p["left"], p["right"], strict=True)
                )
                == 36 * 722
            )
            e, f = m.step(p, e, f)


def test_mixture_and_direction():
    assert m.stationary(m.MIX)[0] == m.stationary(m.MIX)[1]
    before, after = m.stationary([(57, -57, Q(1))])
    assert before != after
    p, C, A = m.chart()
    k, d = m.drives(C, A)
    assert d.dot(C[:, 2]) == 0
    assert C[:, 0].dot(C[:, 2]) == -5
    # A single rim instead of their difference leaks to the long face.
    e, f = m.step(p, list(map(Q, C[:, 0])), [Q()] * C.cols)
    assert f[2] == Q(5, 3)
    assert any(e[i] for i in range(len(e)) if C[i, 2] and C[i, 8])
