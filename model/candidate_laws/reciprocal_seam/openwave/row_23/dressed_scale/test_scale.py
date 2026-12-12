"""Independent grounded-price enumeration and number-resolved detector."""

from fractions import Fraction
from itertools import combinations
import json
import numpy as np
from scipy.linalg import expm
import sympy as sp

from . import study


def test_replay():
    assert study.run() == json.loads(study.FILE.read_text())


def test_other_ground():
    # Ground holder 79, scan every triple modulo a prime and check all hits
    # by direct repricing. No reliance on sorted potential coincidences.
    t, _, _, d, _, _ = study.acquire.chart(1)
    L = sp.Matrix(d.toarray().astype(int))
    G = (L * L.T)[:-1, :-1].inv()
    G = G.row_join(sp.zeros(79, 1)).col_join(sp.zeros(1, 80))
    p = 2147483647
    h = np.array(
        G.applyfunc(lambda r: int(r.p) * pow(int(r.q), -1, p) % p).tolist(),
        dtype=np.int64,
    )
    triples = np.array(list(combinations(range(78), 3)))
    found = []
    checks = 0
    for i, j in t.seams:
        if G[i, i] + G[j, j] - 2 * G[i, j] == 1:
            continue
        tips = np.delete(np.arange(80), [i, j])
        x = h[i] - h[j]
        base = 2 * x[tips][triples].sum(axis=1)
        for idx, b in enumerate([3 * (x[i] + x[j]), 6 * x[i] - 3, 6 * x[j] + 3]):
            for hit in np.flatnonzero((base - b) % p == 0):
                a, b, c = map(int, tips[triples[hit]])
                q = sp.zeros(80, 1)
                for u in [a, b, c]:
                    q[u] = 1
                q[i if idx != 2 else j] = -3
                r = q.copy()
                r[i], r[j] = q[j], q[i]
                diff = (r.T * G * r - q.T * G * q)[0]
                if idx:
                    diff += 9 * (1 - (G[i, i] + G[j, j] - 2 * G[i, j]))
                if not diff:
                    found.append((idx, i, j, a, b, c))
        checks += len(triples)
    assert checks == 7683676
    assert sorted(found) == [(0, 5, 21, 7, 23, 24), (0, 14, 32, 15, 29, 35)]


def test_number_receipts():
    t, C, A, _, _, _ = study.acquire.chart(1)
    K = C.toarray() / np.asarray(A)
    k, U = np.linalg.eigh(K @ C.toarray().T)
    k, U = k[-26:], U[:, -26:]
    e = np.sqrt(4 * k - k * k / 9)
    r = json.loads(study.FILE.read_text())
    scale = r["unit"]
    b = np.diag(np.sqrt(np.arange(1, 12)), 1)
    n = np.arange(len(b))
    for case in r["cases"]:
        # Independent unit seam standard. Matrix exponential supplies
        # all probabilities on a 12-level truncation for each line.
        p = U[t.seams.index(tuple(case["contact"]))] ** 2 / (2 * e)
        assert np.max(abs(p - np.array(case["displacement_power"]) / scale)) < 6e-13
        for tag in ("native", "shifted", "changed"):
            data = case[tag]
            shift = float(Fraction(data.get("static_delta", "0")))
            gain = (
                np.array(r["control_gain"]) / scale if tag == "changed" else np.ones(26)
            )
            prob = np.array(
                [expm(x * (b.T - b))[:, :2] ** 2 for x in np.sqrt(p * gain)]
            )
            for j in range(27):
                incoming = (np.arange(1, 27) == j).astype(int)
                lines = prob[np.arange(26), :, incoming]
                means = lines @ n
                total = shift + e @ (means - incoming)
                second = total**2 + (e * e) @ (lines @ (n * n) - means**2)
                event = np.prod(lines[np.arange(26), incoming]) / 2 if not shift else 0
                assert abs(data["mean"] / scale - total / 2) < 1e-12
                assert abs(data["second"][j] / scale - second / 2) < 2e-12
                assert abs(data["zero_and_moved"][j] / scale - event) < 1e-12
            inferred, _ = study.forecast(data, e)
            assert max(abs(inferred / p - gain)) < 1e-5


def test_held_and_failed_controls():
    r = json.loads(study.FILE.read_text())
    for case in r["cases"]:
        p = np.array(case["displacement_power"]) / r["unit"]
        forecast = case["native"]["zero_and_moved"][0] * (1 - p) ** 2
        observed = np.array(case["native"]["zero_and_moved"][1:])
        changed = np.array(case["changed"]["zero_and_moved"][1:])
        assert max(abs(observed - forecast)) < 2
        assert max(abs(changed[13:] - forecast[13:])) > 4 * 10**8
        assert not any(case["shifted"]["zero_and_moved"])


def test_common_zero_work():
    t, c, A, D, _, _ = study.acquire.chart(1)
    r = json.loads(study.FILE.read_text())
    k, U = np.linalg.eigh((c.toarray() / np.asarray(A)) @ c.toarray().T)
    e = np.sqrt(4 * k[-26:] - k[-26:] ** 2 / 9)
    D = D.toarray().astype(int)
    L = sp.Matrix(D @ D.T)
    G = (L + sp.ones(80)).inv()
    for sign, key in [(1, "forward"), (-1, "reverse")]:
        q = sp.zeros(80, 1)
        for x in [7, 23, 24, 15, 29, 35]:
            q[x] = 1
        q[5] = q[14 if sign == 1 else 32] = -3
        for tag in ("native", "changed"):
            receipt = r["pair"][tag][key]
            g = np.array(r["control_gain"]) / r["unit"] if tag == "changed" else 1
            V = np.zeros(27)
            M = 0.0
            for left, right in [(1, 0), (0, 1), (1, 1)]:
                J = np.zeros(105, dtype=int)
                J[t.seams.index((5, 21))] = 3 * left
                J[t.seams.index((14, 32))] = 3 * right * sign
                end = q + sp.Matrix(D @ J)
                bill = (end.T * G * end - q.T * G * q)[0] / 18
                assert (bill == 0) == (left == right)
                p = (U[:, -26:].T @ J) ** 2 / (18 * e) * g
                M += (float(bill) + e @ p) / 4
                V[1:] += p * e**2 / 2
                if left == right:
                    # Independent diagonal oscillator matrix elements.
                    b = np.diag(np.sqrt(np.arange(1, 12)), 1)
                    amp = np.array(
                        [np.diag(expm(np.sqrt(x) * (b.T - b)))[:2] for x in p]
                    )
                    outcome = (
                        np.prod(amp[:, 0]) ** 2
                        * np.r_[1, (amp[:, 1] / amp[:, 0]) ** 2]
                        / 4
                    )
                    np.testing.assert_allclose(
                        outcome,
                        np.array(receipt["zero_and_both"]) / r["unit"],
                        rtol=0,
                        atol=2e-12,
                    )
            assert abs(M - receipt["mean"] / r["unit"]) < 2e-12
            np.testing.assert_allclose(
                V,
                (np.array(receipt["second"]) - receipt["second"][0]) / r["unit"],
                rtol=0,
                atol=2e-12,
            )
    p = r["pair"]
    assert (
        max(
            abs(
                np.array(p["predicted_forward"])
                - p["native"]["forward"]["zero_and_both"]
            )
        )
        < 9
    )
    assert (
        max(
            abs(
                np.array(p["predicted_forward"])
                - p["changed"]["forward"]["zero_and_both"]
            )
        )
        > 2 * 10**9
    )
