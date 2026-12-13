"""Independent checks of the duration projection and calibrated transfer."""

import json
from pathlib import Path
import numpy as np

from ...runner import check
from ..row_13 import phase_witness as pw
from . import local_mean as m

HERE = Path(m.__file__).parent
REPORT = json.loads((HERE / "local_mean.json").read_text())


def test_replay():
    check(m.read(), REPORT)


def test_full_gates_on_one_charge_layout():
    # Compare the matching expansion to 30 actual diagonal returns.
    e = m.r.e
    chart, q, _, _ = m.r.layouts()
    i = 7031
    predicted = m.double_return(chart, q[i : i + 1])[0][0]
    data = e.m.sector(12)[0]
    rows = m.r.c.sectors(data)[i]
    np.testing.assert_array_equal(np.array(e.m.Q)[data[0][rows[0]]], q[i])
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in e.m.colour()]
    gates = [e.m.gate(j, data, turns) for j in range(11)]
    v = np.zeros((len(data[0]), 5, 30), complex)
    v[rows] = np.eye(30).reshape(6, 5, 30)
    phase = np.exp(-1j * (data[3] ** 2).sum(1) / 108)[:, None, None]
    for layer in chart["layers"] * 2:
        v *= phase
        for j in layer:
            gates[j](v)
    assert abs(np.trace(v[rows].reshape(30, 30)) / 30 - predicted) < 1e-13


def test_joint_protocol_and_phase_origin():
    prior = json.loads(pw.SOURCE.read_bytes())
    t = json.loads((HERE / "residual.json").read_text())
    u = complex(*(np.array(REPORT["delay_two_plus"]) * 2 - 1))
    mu, c, gram, beta = m.calibration(t, u)
    # The two measured covariances determine all first harmonic coefficients.
    np.testing.assert_allclose(gram @ beta, c, rtol=0, atol=1e-14)
    angle = 0.73
    rot = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    for row in [t, *t["sectors"]]:
        row["normalized_u_re"], row["normalized_u_im"] = rot @ [
            row["normalized_u_re"],
            row["normalized_u_im"],
        ]
    t["normalized_re"], t["normalized_im"] = rot @ c
    rates = np.array(prior["sweep_ports"][0]) / prior["unit"]
    prior["sweep_ports"][0] = (
        0.5 + np.einsum("ij,jkl->ikl", rot, rates - 0.5)
    ) * prior["unit"]
    m2, c2, _, beta2 = m.calibration(t, u * np.exp(2j * angle))
    check(m.compare(prior, m2, beta2, c2), REPORT["comparison"])


def test_two_arm_sign_and_erasure():
    # Compare against direct density propagation on a two-level instrument.
    u = np.diag(np.exp(1j * np.array([0.23, -0.52])))
    q = np.array([1, 2j]) / np.sqrt(5)
    d = np.array([[1, 1j], [-1j, 2]]) - 1.5 * np.eye(2)
    z = complex(*REPORT["comparison"]["z"])
    source = np.kron(np.outer(q, q.conj()), np.eye(2) / 2)
    a, b = z * np.kron(u, np.eye(2)), np.kron(np.eye(2), u)
    outcomes = []
    for phase in (1, -1):
        total = 0
        for s in (1, -1):
            f = (phase * a + s * b) / 2
            rho = np.trace(
                (f @ source @ f.conj().T).reshape(2, 2, 2, 2), axis1=0, axis2=2
            )
            np.testing.assert_allclose(rho @ u, u @ rho, atol=1e-14)
            total += s * np.trace(d @ rho).real
        outcomes.append(total)
    assert abs(outcomes[0]) > 0.01
    assert abs(sum(outcomes)) < 1e-14
    expected = (z * (q.conj() @ u @ q) * np.trace(d @ u).conjugate() / 2).real
    assert abs(outcomes[0] - expected) < 1e-14


def test_rational_nominal_bounds():
    prior = json.loads(pw.SOURCE.read_bytes())
    a, b = pw.calibrated(prior["sweep_ports"])
    # beta and reference correction rounded to 1e-8.
    scale = 2 * pw.UNIT * 10**8

    def combine(h):
        return 18625423 * h[0] + 16600532 * h[1]

    x = combine(a) + 31644 * (2 * pw.UNIT) * np.eye(22, dtype=int)
    y = combine(b)
    pw.positive(
        -13602 * (scale // 10**6) * np.eye(12, dtype=int)
        - pw.hermitian(x[:6, :6], y[:6, :6])
    )
    sharp = x.diagonal()[6:]
    assert min(sharp) > -6098 * (scale // 10**6) and max(sharp) < -6061 * (
        scale // 10**6
    )
    assert x[:6, 6:].sum() == 0 and y[:6, 6:].sum() == 0
