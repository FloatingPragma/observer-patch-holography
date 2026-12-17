"""Signed matter motion, independent simplex integration and noise controls."""

from math import comb, exp, gamma, pi, sqrt

import numpy as np
import pytest

from . import joint_audit, packet_audit
from . import wick_motion as app
from .test_motion import same, saved


def test_reports():
    d = app.make()
    same(d, saved("wick_motion"))
    assert d["resolved_fourth"] == 9 and d["rejected_single"] == 8
    assert d["population_gap"] < 8.88e-8
    assert d["peak_gap"][0] < 8.36e-11 and d["peak_gap"][1] < 6.10e-10
    assert d["risk"] < 1.1e-39
    assert d["quadrature_signs"] == [[1, 0], [-1, -1], [1, 1], [1, 1], [-1, -1]]
    pos = d["motion"]
    for m in pos.values():
        assert abs(np.linalg.norm(m["first_displacement"]) - d["probability"]) < 1e-12


def test_actual_crossing_without_pilots():
    # The ordered dwell simplex uses power moments in place of the Bessel
    # density. Recompute the complex transition using no measured signs.
    _, (_, edges, flows, price, shift) = packet_audit.instrument(saved("outer_returns"))
    assert edges[0] == "PK"
    source = saved("wick_motion_signs")
    settings = np.array(source["settings"])
    u, w = joint_audit.simplex(True, degree=5)
    profile = np.ones((len(u), 5))
    profile[:, 0] = u
    diff = shift["K"] - shift["P"]
    g = pi / 4
    # Exact terminal sector. The other exchanges never act at K.
    assert np.array_equal(diff, [-1, 0, 0, 0, 0, 0, 0, 0])
    for n, q in enumerate(saved("wick_motion")["records"], start=1):
        ops = -2j * np.einsum("e,tef->tf", diff, flows[:n]) / 108
        charge = (diff + 2 * price["P"][:n]) @ diff / 108
        f = profile[:, :n]
        gram = ops.conj() @ ops.T
        norm = f @ gram @ f.T
        phase = np.sum((f @ np.triu(gram.imag, 1)) * f, axis=1) - f @ charge
        ket = w * np.exp(1j * (phase - g) - 0.5 * norm.diagonal().real)
        mass = ket.conj() @ np.exp(norm) @ ket
        assert abs(mass - q["observed_probability"]) < 3e-10
        assert abs(sum(ket) - complex(*q["overlap"])) < 3e-10
        for home, y in zip("PW", settings, strict=True):
            probe = y @ flows[n]
            assert np.linalg.norm(probe) < 0.95
            z = f @ (ops @ probe.conj())
            assert max(abs(z)) < 0.09
            direct = q["homes"][home]
            for tag, power, tol in [("second", 2, 2e-9), ("fourth", 4, 2e-9)]:
                assert abs(ket @ z**power - complex(*direct[tag])) < tol


def test_sign_and_clock_controls():
    record = saved("wick_motion_signs")["records"][-1]
    # Invert the imaginary fourth reading at W alone. This keeps its
    # modulus and preserves the packets and the two position predictions.
    record["eyes"][1]["signs"][4][1] = [
        row[::-1] for row in record["eyes"][1]["signs"][4][1]
    ]
    with pytest.raises(AssertionError):
        app.analyse(record)
    all_rows = saved("wick_motion_signs")["records"]
    test = all_rows[-1]
    test["eyes"][1]["signs"][4] = all_rows[3]["eyes"][1]["signs"][4]
    with pytest.raises(AssertionError):
        app.analyse(test)
    test = saved("wick_motion_signs")["records"][3]
    a, b, c, r = test["overlaps"]
    test["overlaps"] = [b, a, c, r]
    with pytest.raises(AssertionError):
        app.analyse(test)


def test_spectral_and_integration_allowances():
    for k, c, cap in [(1, 0, 4), (2, 1, 13), (4, 6, 754)]:
        m = c * c + sum(
            comb(2 * k, j)
            * 0.7 ** (2 * k - j)
            * 2 ** (j / 2)
            * gamma((j + 1) / 2)
            / sqrt(pi)
            for j in range(2 * k + 1)
        )
        assert m < cap
    # Cauchy discs of radius 3 about [0,1]. On those discs |z|, |1-z|
    # <=4. Include a bound for the complex response polynomial.
    upper = exp(2 * pi + 0.6 + 0.16)
    assert upper / (41 * comb(40, 20) ** 2 * 3**40) < 1e-37
    # Rotation of both local phase meters together leaves the sign.
    for r in saved("wick_motion")["records"]:
        for m in r["homes"].values():
            t = np.exp(1.82j)
            q, b = (complex(*m[k]) * t for k in ["second", "fourth"])
            assert abs((q.conjugate() * b).imag - m["quadrature"]) < 1e-19
