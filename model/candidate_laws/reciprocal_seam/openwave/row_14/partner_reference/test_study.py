"""Independent static least squares, dynamic propagation and response controls."""

import json
import networkx as nx
import numpy as np
from . import study as s

DATA = json.loads((s.HERE / "result.json").read_bytes())
LAYOUTS = [s.src.MAIN, s.src.REVERSE]


def test_replay():
    assert DATA == s.run()


def test_direct_prices_and_offsets():
    t, m, D, _, _ = s.chart()
    full = np.linalg.pinv(D)
    for case, ((u, v, x, y), pairs) in zip(DATA["cases"], LAYOUTS, strict=True):
        R = [u, v, x, *sum(pairs, ())]
        exterior = m.graph.subgraph(set(range(80)) - set(R))
        global_pass = set(exterior)
        z = case["route"][-1]
        for k, row in enumerate(case["comparisons"]):
            q = np.zeros(80)
            q[R[3:]] = 1
            q[[x if k else u, v]] = -3
            core = np.linalg.lstsq(D[R], q[R], rcond=None)[0]
            N = core @ core / 18
            q[v] = 0
            g = np.linalg.lstsq(D[R], q[R], rcond=None)[0]
            fields = {i: full @ q - 3 * full[:, i] for i in exterior}
            prices = {i: a @ a / 18 for i, a in fields.items()}
            P = g @ g / 18
            assert min(prices.values()) > P + DATA["offset"] > N
            global_pass &= {
                i
                for i, f in fields.items()
                if (f + fields[y]) @ (f + fields[y]) / 72 < N
            }
            np.testing.assert_allclose(
                [N, P, min(prices.values()), prices[y], prices[z]],
                [row[w] for w in ["neutral", "positive", "least", "first", "second"]],
                rtol=0,
                atol=1e-10,
            )
            # Seven distinct unshifted remainder vectors saturate a Gram inequality.
            X = np.stack([fields[i] - g for i, w, W in row["support"]])
            assert np.linalg.matrix_rank(X, tol=1e-9) == 6
            G = X @ X.T / 18
            assert np.linalg.eigvalsh(G).min() > -1e-12
            assert np.linalg.eigvalsh(G - DATA["offset"]).min() < -0.01
            assert (
                np.linalg.norm(X.T @ np.array([w for i, w, W in row["support"]])) < 1e-8
            )
            # At every price *above* the bound the pair fails even the triangle inequality.
            d = np.linalg.norm(fields[y] - fields[z]) / np.sqrt(18)
            assert np.sqrt(prices[y] - N) + np.sqrt(prices[z] - N) < d
            # A price per load makes a sign-reversing assignment possible with extra energy.
            assert np.linalg.eigvalsh(G + 1 - DATA["offset"]).min() > 0
        assert (
            sorted([nx.shortest_path_length(exterior, y, i), i] for i in global_pass)
            == case["qualifying"]
        )


def test_electric_pulses():
    t, m, D, f, _ = s.chart()
    C = f.c
    A = f.area
    for case, ((u, v, x, y), pairs) in zip(DATA["cases"], LAYOUTS, strict=True):
        q = np.zeros(80)
        q[[u, v]] = -3
        q[list(sum(pairs, ()))] = 1
        origin = np.linalg.lstsq(D, q, rcond=None)[0]

        def pulse(i, j):
            return np.sign(j - i) * np.eye(105)[t.seams.index(tuple(sorted((i, j))))]

        R = case["route"]
        path = [pulse(i, j) for i, j in zip(R, R[1:])]
        for r in case["runs"]:
            a, b = r["key"]
            initial = origin + 3 * ((a == "U") * pulse(u, x) + (b == "U") * pulse(v, y))
            E = np.column_stack([initial, initial])
            flux = np.zeros((len(A), 2))

            def advance():
                flux[:] -= C.T @ E / 3
                E[:] += C @ (flux / A[:, None]) / 3

            def total():
                field = E[:, 1]
                B = flux[:, 1] / A
                return (field @ field + B @ flux[:, 1] - field @ C @ B / 3) / 18

            for d, w in zip(path, r["work"], strict=True):
                advance()
                before = total()
                if b == "U":
                    E[:, 1] += 3 * d
                assert abs(total() - before - w) < 1e-10
            volts = []
            for n in range(max(s.SLOTS) + 2):
                advance()
                value = sum(path) @ (E[:, 1] - E[:, 0])
                if n in s.SLOTS:
                    volts.append(value)
            if b == "L":
                assert not any(volts)
                continue
            np.testing.assert_allclose(
                volts, case["detector"]["rates"], atol=1e-9, rtol=0
            )
            assert abs(value - case["detector"]["held"]) < 1e-9
            assert abs(volts[0] - r["voltage"]) > 0.36
