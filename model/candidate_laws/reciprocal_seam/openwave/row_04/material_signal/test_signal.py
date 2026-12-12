"""Cross-check the optical overlap with the time-domain electric record."""

import json
from math import log, sqrt, pi, floor
import numpy as np
from . import measure as m
from ..released_memory import measure as impulse

D = json.loads(m.FILE.read_bytes())


def test_reproduce():
    m.check(m.run(), D, m.TOL)


def test_birth_clocks():
    t, c, area, _, sites, _ = m.src.chart(1, False)
    idx = [t.seams.index(e) for e in sites]
    assert idx == D["ordinary"]["indices"]
    response = impulse.history(c.toarray(), area * 6, idx)
    for row in D["ordinary"]["rows"]:
        i, j, k = row["positions"]
        for name in ("reported", "unread"):
            data = row[name]
            for direction, (a, b) in enumerate([(i, j), (j, i)]):
                v = np.zeros(2)
                for z in range(2):
                    angle = (
                        data["axis"][direction] / m.U
                        - pi * z * data["turns"][direction]
                    )
                    for y in range(2):
                        q = {b: y, k: z}
                        bit = sum(q[h] << r for r, h in enumerate(sorted(q)))
                        v[y] += (
                            row["sign"]
                            * np.exp(response[a, row["age"], bit] + 1j * angle).imag
                            / 4
                        )
                assert abs((v[0] - v[1]) * m.U - data["response"][2 * direction]) < 2
                assert abs(sum(v) * m.U - data["bias"][1 - direction]) < 2
        assert row["reported"]["two"] > 0.8072 * m.U
        assert row["reported"]["two"] > row["unread"]["two"]


def test_counters():
    assert len(D["cases"]) == 4
    e = sqrt(2 * log(7200) / 2**21)
    for c in D["cases"]:

        def score(counts, alone=False):
            a, b, c, d = counts
            assert min(counts) >= 0 and sum(counts) == 2**21
            return (a + d - b - c) / 2**21 if not alone else (a + c - b - d) / 2**21

        x, y = c["ordinary"]
        w = (score(x) + score(y) - abs(score(y, True)) - 3 * e) / 2
        h = (
            sum((-1) ** i * score(a, i >= 4) for i, a in enumerate(c["confirmation"]))
            / 6
        )
        assert floor(w * m.U) == c["lower"] > 0.9713 * m.U
        assert floor((1 + h - e) / 2 * m.U) == c["six"] > 0.9827 * m.U
        assert all(c[k] < 2 * m.U / 3 for k in ("missing", "suppressed", "marked"))
        assert c["marked"] == c["missing"]
        assert len(c["rows"]) == 14


def test_reference_and_independent_optics():
    t, c, area, *_ = m.src.chart(1, False)
    u, d, _ = np.linalg.svd(c.toarray() / np.sqrt(area), full_matrices=False)
    k = d[:-1] ** 2
    nu = np.sqrt(k * (1 - k / 36))
    A = u[[t.seams.index(tuple(x)) for x in D["contacts"]], :-1] / (2 * np.sqrt(nu))
    n = D["half"]
    R = (1 - k / 18 - 1j * nu / 3) ** n
    price = float(m.Fraction(D["clock_price"]))
    G = m.launch(*A, R, n * price / 12)
    r = m.transfer(G, 1)
    x = next(a for a in D["cases"][0]["rows"] if a["age"] == n)
    np.testing.assert_allclose(
        np.diag(r)[1:], np.array(x["response"]) / m.U, rtol=0, atol=1e-10
    )
    # Obtain the decoded Kraus operators from independent environmental flags.
    w, V = np.linalg.eigh(G)
    assert min(w) > 0
    ops = []
    for flag in (V * np.sqrt(w)).T:
        for bit in (1, -1):
            H = np.array([[1, -1j], [1, 1j]]) / np.sqrt(2)
            K = (
                (m.Z if bit < 0 else m.ID)
                @ H
                @ flag.reshape(2, 2).T
                @ np.diag([1, -1j * bit])
                / 2
            )
            ops.append(K)
    np.testing.assert_allclose(sum(L.conj().T @ L for L in ops), m.ID, atol=1e-12)
    q = np.array([[np.trace(L @ P) / 2 for P in (m.ID, *m.AXES)] for L in ops])
    np.testing.assert_allclose(
        4 * (q[:, 0].conj() @ q[:, 1:]).real, r[1:, 0], atol=1e-12
    )
    for v in (np.zeros(3), np.array([0.2, 0.4, -0.8]), np.array([1.0, 0.0, 0.0])):
        rho = (m.ID + sum(a * P for a, P in zip(v, m.AXES))) / 2
        F = sum(abs(np.trace(rho @ L)) ** 2 for L in ops)
        assert (
            abs(F - np.trace(r) / 4 - r[3, 0] * v[2] / 2 - sum(abs(q[:, 1:] @ v) ** 2))
            < 2e-12
        )
        assert F >= x["two"] / m.U - 1e-10
    # Discard A. No choice of B-only readout distinguishes the phases.
    for P in m.AXES[:2]:
        np.testing.assert_allclose(
            np.trace(m.prepare(G, P).reshape(2, 2, 2, 2), axis1=0, axis2=2),
            0,
            atol=1e-12,
        )
