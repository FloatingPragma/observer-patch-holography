"""Cross-check via real seam dynamics, a five-word return and direct sign integrals."""

from math import pi, sqrt
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import j0
from model.candidate_laws.reciprocal_seam.openwave.row_04.passive_origin import (
    passive as p,
)


def data():
    return json.loads((p.HERE / "result.json").read_bytes())


def test_return_columns_and_late_correction():
    terms = p.src.repair_terms(6, 0)
    beta = np.array([0.0, *[float(t.amplitude) for t in terms]])
    blank = np.eye(5)[0]
    inverse = np.eye(5) - np.outer(blank - beta, blank - beta)
    stay = [i + 1 for i, t in enumerate(terms) if t.flux == 0]
    moved = [i + 1 for i, t in enumerate(terms) if t.flux == 3]
    assert len(stay) == len(moved) == 2
    nodes, weights = np.polynomial.hermite.hermgauss(12)
    for rec in data()["records"]:
        s = rec["norm_squared"]
        coherent = [np.exp(-s / 2)]
        for n in range(1, 12):
            coherent.append(coherent[-1] * sqrt(s / n))
        radiation = np.zeros((5, 12), complex)
        radiation[stay, 0] = beta[stay]
        radiation[moved] = beta[moved, None] * coherent
        for case in rec["extrema"]:
            phase = case["phase"]

            def output(a):
                branches = radiation.copy()
                branches[moved] *= np.exp(1j * (phase + a))
                return inverse @ branches

            calibration = np.linalg.norm(output(-pi / 2)[0]) ** 2
            assert abs(calibration - case["blank_quarter"]) < 1e-10
            for err in [-0.0034, 0, 0.0034]:
                y = output(1 - 2 * calibration + err)
                rate = np.linalg.norm(y[stay]) ** 2
                assert rec["rate_min"] < rate < rec["rate_max"]
                assert np.linalg.norm(y[stay, 1]) ** 2 / rate > rec["packet_lower"]
            # Coherently store one address bit. Undo the charge column, keep
            # all stay copies, and project that bit after the terminal G read.
            pointer = np.zeros((5, 2, 12), complex)
            pointer[stay, 0] = radiation[stay]
            pointer[moved, 1] = radiation[moved] * np.exp(1j * phase)
            held = np.einsum("ab,bcf->acf", inverse, pointer)[stay]
            assert abs(np.linalg.norm(held) ** 2 - 0.25) < 1e-14
            late = np.zeros(12)
            for xi, w in zip(nodes, weights, strict=True):
                G = case["steady"] + sqrt(2) * xi * data()["late_pointer_sd"]
                turn = np.exp(1j * (9 + 6 * G) / 108)
                y = (held[:, 0] + turn * held[:, 1]) / sqrt(2)
                late += w / np.sqrt(pi) * (abs(y) ** 2).sum(axis=0)
            assert abs(late.sum() - rec["late_rate"]) < 1e-10
            assert late[1] / late.sum() > rec["late_packet_lower"]


def test_sharp_motions():
    t, c, a, D, strict, _ = p.src.chart(1)
    # Diagonalize on the seam side, independently of the area chart solver.
    C = c.toarray()
    k, V = np.linalg.eigh((C / a) @ C.T)
    V = V[:, k > 1e-8]
    k = k[k > 1e-8]
    nu = np.sqrt(k * (1 - k / 36))
    for key, rec in zip(sorted(strict), data()["records"], strict=True):
        j = t.seams.index(key)
        s = np.sum(k * V[j] ** 2 / (36 * nu))
        assert abs(s - rec["norm_squared"]) < 1e-10
        # Recover the one-record phase with the longitudinal projection
        # and the transverse Weyl product computed separately.
        projector = np.linalg.pinv(D.toarray())
        j0 = 3 * np.eye(len(t.seams))[j]
        J = projector @ (D @ j0)
        for case in rec["extrema"]:
            q = np.zeros(80)
            q[key[0]] = -3
            q[case["guards"]] = 1
            G = projector @ q
            cost = -(2 * G @ J + J @ J) / 108
            self_phase = -np.sum(9 * V[j] ** 2 / (36 * nu) * nu / 3)
            assert abs(cost + self_phase - case["phase"]) < 1e-10
        d = -1j * np.sqrt(k) * V[j] / (6 * np.sqrt(nu))
        R = 1 - k / 18 - 1j * nu / 3
        station = t.seams.index(p.local.PAIR)
        A = 3 * np.sqrt(k / nu) * V[station]
        signal = p.sharp(p.local.Field(C, a, t.seams, 1), key)
        model = (
            2 * (R[None, :] ** np.arange(1, len(signal) + 1)[:, None] @ (A * d)).real
        )
        np.testing.assert_allclose(signal, model, atol=2e-12, rtol=0)
        stopped = (
            abs(np.asarray([R**n for n in p.src.WAITS]) @ (abs(d) ** 2)) / s
        ) ** 2
        for r, ub in zip(stopped, rec["frozen_upper"], strict=True):
            measured = r * s * np.exp(-r * s) / (2 * (1 - np.exp(-s / 2)))
            assert 0 < ub - measured < 0.0011


def test_signed_detector():
    # Direct finite radial averages of the actual conditional characteristic
    # function, without projecting on number or invoking the count formula.
    for rec in data()["records"]:
        s = rec["norm_squared"]
        norm = 2 * (1 - np.exp(-s / 2) * np.cos(p.ANGLE))

        def signal(t):
            return np.exp(-t) * (1 - t) * (1 + (j0(2 * sqrt(t * s)) - 1) / norm)

        one = quad(signal, 0, 40, epsabs=1e-13)[0] / p.local.W1
        empty = quad(lambda t: np.exp(-t) / 2, 0, 40)[0]
        assert abs(one - rec["one_sign_min"]) < 2e-10
        assert abs(empty - 0.5) < 1e-14
        assert abs(p.local.bounds(one, empty, p.ERR)[0] - rec["packet_lower"]) < 2e-10


def test_receipt():
    assert p.run() == data()


def test_unknown_placements():
    from itertools import combinations
    import sympy as sp

    # Different grounding, integral susceptibilities and all 228,228 guard sets.
    t, _, _, D, _, _ = p.src.chart(1)
    A = sp.Matrix(D.toarray()[:-1].astype(int))
    L = (A * A.T).inv()
    for rec in data()["records"]:
        x, y = rec["owners"]
        v = [*(L * A[:, t.seams.index((x, y))]), sp.Integer(0)]
        den = int(sp.ilcm(*[int(z.q) for z in v]))
        response = [int(z * den) for z in v]
        signs = [
            sum(response[k] for k in g) - 3 * response[x]
            for g in combinations(sorted(set(range(80)) - {x, y}), 3)
        ]
        assert len(signs) == rec["placements"]
        lo, hi = sorted([rec["extrema"][0]["steady"], rec["extrema"][1]["steady"]])
        assert abs(min(signs) / den - lo) < 1e-10
        assert abs(max(signs) / den - hi) < 1e-10
        s = rec["norm_squared"]
        angle = np.array([(9 + 6 * z / den) / 108 for z in signs])
        cutoff = np.arccos((1 - s * np.exp(-s) / 1.88) / np.exp(-s / 2))
        assert np.sum(abs(angle) > cutoff) == rec["unadjusted_below_94"]
        # The recorded extreme pair already excludes a universal fixed turn.
        assert np.ptp(angle) > 2 * cutoff
