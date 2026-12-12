"""Checks using only saved counts, the contacts and exact integer pulse identities."""

import json
from math import exp, log, pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.sphere import (
    Survey,
)

HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "readings.json").read_text())
BASE = json.loads((HERE.parents[1] / "readings.json").read_text())


def test_recover_from_parity():
    assert D["run"] == BASE["run"]
    total = D["shots"]
    banks = sum(
        len(r["gram"]) + sum(map(len, r["signs"])) + 1 for r in D["rows"].values()
    )
    assert banks == 1190
    err = D["error"]
    delta = 2 * sqrt(log(2 * banks / 0.01) / (2 * total)) + 1e-12
    assert delta < err
    for q, rows in D["rows"].items():
        assert abs(1 - 2 * rows["copied"] / total) < err
        f = BASE["calibration"]["stationary"][q]["gap"]
        a, b = np.array(rows["signs"])
        z = (b - a) / total
        assert f[0] < z[0] < f[1]
        assert abs((a + b) / total - 1).max() < err
        T = np.eye(len(z))
        for (i, j), count in zip(
            zip(*np.triu_indices(len(z), 1)), rows["gram"], strict=True
        ):
            T[i, j] = T[j, i] = 1 - 2 * count / total
        assert np.linalg.eigvalsh(T).min() > 0
        prior = 0
        for claim, point in zip(rows["bounds"], rows["forecast"][:4], strict=True):
            n = claim["faces"]
            mask = np.r_[True, np.tile(np.arange(len(D["sites"])) < n, 2)]
            B = T[mask][:, mask]
            r = z[mask]
            # Verify a rational approximation to each displayed witness.
            m = 10**9
            u = np.rint(m * np.linalg.solve(B, r)).astype(object)
            u = np.array(list(map(int, u)), dtype=object)
            p = (B * total).astype(np.int64).astype(object)
            norm = sum(abs(u)) / m
            fit = (2 * m * (u @ (b - a)[mask]) - u @ p @ u) / (total * m * m)
            assert fit - delta * (2 * norm + norm * norm) > claim["squared_lower"]
            assert prior < claim["squared_lower"] < point["periodic"] <= point["real"]
            prior = claim["squared_lower"]
        assert prior > ({"1": 0.99963, "4": 0.98191}[q])


def test_periodic_obstruction():
    s = Survey(4)
    h = np.array(list(map(int, D["lift"]["mod7"])))
    L = nx.laplacian_matrix(s.dual, nodelist=list(range(len(h))))
    amp = L @ h
    assert not np.any(amp % 7) and sum(amp) == 0
    for q, r in D["rows"].items():
        i = s.full.index[tuple(r["edge"])]
        assert int(q) * sum(h[j] * z for j, z in s.full.sides[i]) % 7
    # Shift by 45^n multiples of this flux. The first n moments in
    # each time direction still differ only by whole turns.
    n = 6
    x = 45**n * (amp // 7)
    y = x.copy()
    den = np.array([s.dual.degree(i) for i in range(len(h))])
    for _ in range(n):
        assert not np.any((30 * y) % den)
        w = L @ ((30 * y) // den)
        assert not np.any(w % 45)
        x, y = y, 2 * y - x - w // 45


def test_causal_filter():
    s = Survey(4)
    N = len(s.dual)
    L = nx.laplacian_matrix(s.dual, nodelist=list(range(N)))
    diag = 1 / (9 * np.array(s.full.areas, float))

    def R(x):
        return L @ (diag * x)

    def H(x):
        return R(x) - R(R(x))

    m = 7
    weights = np.array([1])
    for _ in range(m):
        weights = np.convolve(weights, [-1, 3, -4, 3, -1])
    assert sum(abs(weights)) <= 12**m
    x = np.eye(1, N, 0)[0] - np.eye(1, N, 1)[0]
    seq = [x, np.roll(x, 1)]
    for _ in range(4 * m):
        seq.append(2 * seq[-1] - seq[-2] - R(seq[-1]))
    for start in (0, 1):
        c = seq[2 * m + start]
        for _ in range(m):
            c = H(c)
        assert (
            max(abs(weights @ np.stack(seq[start : start + len(weights)]) - c)) < 1e-7
        )
    v = sqrt(12) / 36
    assert exp(-16 * N * v / (16**m)) > 0.999985
    for q, logs in D["lift"]["tail_log10_ceiling"].items():
        for d, z in enumerate(logs):
            assert log(2 * N) - pi**2 * 16**d / (2 * v * int(q) ** 2) < z * log(10)
