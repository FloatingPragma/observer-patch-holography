"""Certify the perturbation and check via dihedral angles and Schläfli."""

import json
from itertools import combinations
from math import factorial

from flint import arb, ctx
import numpy as np

from . import curved_faces as f, mixed_area as m


def test_curved_budget():
    with ctx.workprec(160):
        x, d = f.certificate()
        for a, b in zip(m.reference()[:4], x, strict=True):
            assert abs(a - b) < arb(".00001")
        assert m.s.reference()[0][-1] > arb(".0019")
        assert d[2] > arb(".96")
        # The six centred pair signs are orthogonal in the 81-word stock.
        z = (m.ODD - m.EYE / 3).reshape(6, -1)
        np.testing.assert_allclose(z @ z.T, 18 * np.eye(6), atol=1e-13, rtol=0)
        norm2 = sum(v * v for v in d + d[:2]) / 5000**2
        assert norm2 < arb("1.28e-7")
        # Compare the *same* 27-label instrument at its two endpoints.
        beta = m.s.calibration()[2]
        levels = [arb(0), (3 - arb(3).sqrt()) / 2, (3 + arb(3).sqrt()) / 2, arb(3)]
        z = sum(
            int(n) * (-beta * q).exp()
            for n, q in zip(m.s.m.e.RANKS, levels, strict=True)
        )
        assert (-3 * beta).exp() / z > arb(".0018")
        assert beta > arb("1.20883")
        loss = norm2 / (6 * arb(".0018"))
        assert loss < arb(".000012")
        # Two-stock area bound. Only the upper arm can reduce this gap.
        gap = 2 * beta / 5000 - loss
        assert gap > arb(".000471532") and gap / 2 > arb(".00023576")


def schlafli(x, k, sites):
    """Independent gradient. Integrate only the normalization of the volume."""
    n = len(sites)
    d = n - 1
    edges = list(combinations(range(n), 2))
    g = np.eye(n)
    dg = np.zeros((4, n, n))
    lengths = {}
    for i, j in edges:
        h = f.ID[sites[i]][sites[j]]
        a = np.sqrt(complex(k * x[h]))
        g[i, j] = g[j, i] = np.cos(a).real
        dg[h, i, j] = dg[h, j, i] = -k * (np.sin(a) / a).real / 2
        lengths[i, j] = np.sqrt(x[h])
    h = np.linalg.inv(g)
    dh = -h @ dg @ h
    angle = 0
    diff = np.zeros(4)
    for i, j in edges:
        w = -np.sign(k) / np.sqrt(h[i, i] * h[j, j])
        c = w * h[i, j]
        dc = w * dh[:, i, j] - c / 2 * (dh[:, i, i] / h[i, i] + dh[:, j, j] / h[j, j])
        da = -dc / np.sqrt(1 - c * c)
        angle += np.arccos(c)
        ridge = tuple(q for q in range(n) if q not in (i, j))
        diff += da * (lengths[ridge] if d == 3 else 1) / ((d - 1) * k)
    if d == 2:
        size = (angle - np.pi) / k
    else:
        # Integrate on the unit cube with a barycentric change of variables.
        a, w = np.polynomial.legendre.leggauss(8)
        u, v, t = np.meshgrid(*[(a + 1) / 2] * 3)
        wt = np.prod(np.meshgrid(*[w / 2] * 3), axis=0) * (1 - u) ** 2 * (1 - v)
        points = np.stack((u, (1 - u) * v, (1 - u) * (1 - v) * t), axis=-1)
        b = (g[1:, 1:] / np.outer(g[0, 1:], g[0, 1:]) - 1) / k
        h2 = np.sum((points @ b) * points, axis=-1)
        size = np.sqrt(np.linalg.det(b)) * np.sum(wt / (1 + k * h2) ** 2)
    return 8 * factorial(d) ** 2 * size * diff


def test_independent_angles():
    with ctx.workprec(160):
        x = [1 + y for y in m.reference()[:4]]
        for k in (-0.01, -0.001, 0.001, 0.01):
            for sites in [(0, 1, 2, 3), (0, 1, 3), (0, 1, 2)]:
                row = f.simplex(x, arb(k), sites[1:])
                actual = schlafli(list(map(float, x)), k, sites)
                for a, b in zip(row, actual, strict=True):
                    assert a.rad() < arb(".0072" if abs(k) == 0.01 else ".00008")
                    assert abs(a.mid() - float(b)) < a.rad() + arb("2e-8")


def test_matched_arm_tag():
    # Start at pre-A on 123. Replace 4 with v. Final turns 01,45 in B are
    # immaterial to the readout at 2. All other arms and outcomes are summed.
    central = m.EYE - (1 + 1j) * m.ODD[3]
    early = np.zeros((27, 27), complex)
    first = np.zeros_like(early)
    for basis in m.one_visit.bases():
        for v in basis.T:
            enter = np.kron(np.eye(27), v[:, None])
            read = np.kron(np.eye(3), np.kron(v.conj()[None, :], np.eye(9)))
            after = m.L @ m.R @ enter
            for detector, amp in (
                (early, read @ after),
                (first, read @ central @ after),
            ):
                detector += amp.conj().T @ amp / 12
    np.testing.assert_allclose(early, np.eye(27) / 3, rtol=0, atol=2e-15)
    # Pull back the replacement and express the effect at the mixed cut.
    cut = m.L @ np.kron(first, np.eye(3)) @ m.L.conj().T
    np.testing.assert_allclose(cut, 5 * m.EYE / 12 + m.ODD[3] / 4, rtol=0, atol=2e-15)
    with ctx.workprec(160):
        _, d = f.certificate()
        gain = (1 - d[0]) / 8
        assert gain > arb(".133") and 1 / gain < arb("7.52")
        assert 2 * gain / 5000 > 2 * arb(".0000266")


def test_angle_at_290():
    # At holder 2 on face 124 the two radial sides are a,b. The opposite
    # side is c. Bound the derivative in the entire certified tangent box.
    with ctx.workprec(160):
        p, d = f.certificate()
        k = arb(0, ".01")
        x = [
            1 + y + arb(0, ".00001") + arb(0, ".0002") * h
            for y, h in zip(p, d, strict=True)
        ]
        (a, b, c), rates = zip(*(f.kernel(w, k) for w in x[:3]), strict=True)
        da, db, dc = [t * h for t, h in zip(rates, d[:3], strict=True)]
        u, v = 2 * a - k * a * a, 2 * b - k * b * b
        num = a + b - c - k * a * b
        dn = (1 - k * b) * da + (1 - k * a) * db - dc
        cs = num / (u * v).sqrt()
        assert arb(".394") < cs < arb(".408")
        dcoss = dn / (u * v).sqrt() - cs * ((1 - k * a) * da / u + (1 - k * b) * db / v)
        slope = -dcoss / (1 - cs * cs).sqrt()
        assert arb(".498") < slope < arb(".953")
        assert 2 * slope / 5000 > 2 * arb(".0000996") and 1 / slope < arb("2.009")
    # Control on the actual rounded flat endpoints. Reconstruct the angle
    # by the area and the two incident sides, holding the area fixed.
    data = json.loads(m.OUT.read_text())

    def sides(name):
        return 1 + np.asarray(data["cases"][name]["odd"][:3]) / data["scale"]

    a, b, c = sides("reference")
    twice_area = np.sqrt(a * b - (a + b - c) ** 2 / 4)

    def angle(name):
        a, b, _ = sides(name)
        return np.arcsin(twice_area / np.sqrt(a * b))

    assert abs(angle("matched1") - angle("matched-1") - 0.00028962124) < 1e-10
