import json
import numpy as np
from . import study as s

DOC = json.loads((s.HERE / "result.json").read_text())


def test_replay():
    s.check(s.run(), DOC, {}, floats=s.TOL)


def test_independent_meter():
    t, _, D, _, _ = s.prev.prior.chart()
    for r in DOC["field"]:
        q = np.zeros(80)
        a, b = r["word"]
        q[[73, 75, 48, 52, 54, 55]] = 1
        q[[34 if a == "L" else 53, 56 if b == "L" else 40]] = -3
        g = np.linalg.pinv(D) @ q
        x = g[t.seams.index((34, 35))]
        assert abs(r["voltage"] - x) < 1e-10
        assert abs(r["work"] - 0.5 - r["write"] * x / 9) < 1e-10
        # Bare drive on a sharp owner-vacancy booking fails Gauss at the receiver.
        assert abs(r["missing"]) == 3 and r["missing"] == -r["write"]


def test_traced_pair():
    W, _ = s.settings()
    t = abs(W[0, 1]) ** 2
    assert abs(t - DOC["menu"]["trials"][3][1]) < 1e-10
    # Explicit 2 x 2 x 3 unitary including the receiver, without using swap paths.
    gate = np.eye(6, dtype=complex)
    for group in ([0, 4], [1, 5]):
        gate[np.ix_(group, group)] = W
    for i in (0, 1):
        initial = np.zeros((2, 2, 3), complex)
        initial[i, 1 - i, 1] = 1
        h = gate.reshape(2, 3, 2, 3)
        a = np.einsum("bnjc,acik,ijk->abn", h, h, initial)
        p = [np.linalg.norm(a[0, 1] + z * a[1, 0]) ** 2 / 2 for z in (1, -1)]
        assert np.allclose(p, DOC["parity"]["same"][:2], atol=1e-10, rtol=0)
        assert np.isclose(p[1] - p[0], 2 * t * (1 - t))
        assert np.isclose(a[0, 1, 1] * a[1, 0, 1].conjugate(), -t * (1 - t))


def test_short_bank():
    # Two remaining sectors suffice at or below one half with a mixed input.
    for rate in (0, 0.3454915028, 0.5):
        b = np.sqrt(2 * rate)
        a = np.sqrt(1 - b * b)
        U = np.eye(4)
        U[np.ix_([0, 3], [0, 3])] = [[a, -b], [b, a]]
        H = np.diag([0, s.Z, -s.Z, 0])
        assert np.linalg.norm(H @ U - U @ H) == 0
        for i in (0, 1):
            terms = (abs(U.reshape(2, 2, 2, 2)[1 - i, :, i, :]) ** 2).sum(axis=0)
            assert abs(terms.mean() - rate) < 1e-12
    assert DOC["capacity"]["margin"] > 0
    # Spatially uniform uncharged bank and two opposite disjoint shifts.
    for z in (0.155, 0.1550001, 0.18):
        E = np.array([-z, 0, z])
        incoming = np.array([0.05, 0.9, 0.05])
        overlap = np.abs(E[:, None] + z * np.array([-1, 1])) <= 0.155
        if z > 0.155:
            assert sum(incoming @ overlap) <= 1
        else:
            assert sum(incoming @ overlap) > 1


def test_mean_work_control():
    # Both input columns include the no-flip outcomes. Reuse the same
    # compensating register and change only its price per unit charge.
    W, _ = s.settings()
    bills = []
    for z in (0.0, 0.18):
        responses = np.array(s.bank(W, z))
        np.testing.assert_allclose(
            responses, DOC["alternative"]["charge_rates"], rtol=0, atol=2e-10
        )
        change = responses @ np.array([-z, 0.0, z])
        bills.append(change[0] - change[1])
        assert abs(bills[-1] - z * (abs(W[1, 0]) ** 2 + abs(W[0, 1]) ** 2)) < 2e-10
    assert bills[0] == 0 and abs(bills[1] - 0.2174241043) < 1e-9
    assert 2 * (abs(W[1, 0]) ** 2 - 0.01) * 0.177254 > 0.21056
