"""Forward density propagation, detector controls and exact low-rank alternatives."""

from fractions import Fraction as Q
from math import erfc, log, pi, sqrt

import numpy as np
import pytest

from ...openwave.row_27 import fork_light
from . import end_certificate as cert
from . import end_map, end_tracks, loop_motion, loop_reading, visit_clock
from . import loop_certificate as proof
from .registration import digest
from .test_boundary_ruler import BIG, gates
from .test_motion import same, saved

G, H, I = 6, 7, 8
STEPS = gates(BIG)
U = np.linalg.multi_dot(STEPS[::-1])
X = np.array(saved("end_map")["integer_positions"])
UNIT = np.eye(9, dtype=complex)


def test_live_apertures():
    rec = loop_reading.read()
    assert rec["field_sha256"] == digest(fork_light.OUT)
    import json

    read = fork_light.cached(json.loads(fork_light.OUT.read_bytes())["ports"])
    ids = rec["addresses"]
    # Rebuild all six orientations on the common loop. The other
    # face at H is outside the supplied principal block.
    patches = [
        fork_light.cells(read, (ids[key], p))
        for key, p in [("G", 3), ("G", 1), ("P", 0)]
    ]
    assert list(map(len, patches)) == [96, 6, 6]
    assert {k for k, p in patches[1]} == {ids[j] for j in "GHJPKI"}
    for label in "ABCDEF":
        assert all((ids[label], p) in patches[0] for p in read(ids[label]))

    def contrast(node, port):
        a = ids[node]
        b, live = read(a)[port]
        assert live
        q = fork_light.OTHER[port]
        assert read(b)[q] == (a, True)
        return [int((a, port) in patch) - int((b, q) in patch) for patch in patches]

    assert contrast("G", 3) == contrast("I", 2) == [1, -1, 0]
    assert contrast("I", 8) == [-1, 1, 0]
    assert contrast("G", 10) == [0, 0, 0]
    assert contrast("K", 3) == [0, 1, -1] and contrast("K", 1) == [-1, 0, 1]
    assert contrast("H", 8) == [0, -1, 0] and contrast("H", 2) == [1, 0, 0]
    probes = rec["field_responses"]
    assert probes["G3"] == probes["reverse I8"]
    for receiver, sign in [("H", 1), ("K", -1)]:
        assert [Q(i) * sign for i in probes["G3"][receiver]] == [Q(1, 3), Q(1, 48)]
        assert [Q(i) * sign for i in probes["I8"][receiver]] == [Q(-1, 3), Q(-1, 48)]
        assert probes["P0"][receiver] != probes["G3"][receiver]
        assert probes["G10"][receiver] == ["0", "0"]
    # All four receive on seams distinct from either launching port.
    assert all(
        read(ids[a])[p][0] not in {ids["G"], ids["I"]}
        for a, ls in rec["receiver_ports"].items()
        for p in ls
    )
    control = rec["paired_sum_control"]
    assert np.array_equal(np.array(control["H"]), -np.array(control["K"]))
    assert (
        sum(
            abs(a + b) > control["units"] / 8
            for a, b in zip(control["H"], control["independent_K"], strict=True)
        )
        == 47
    )


def test_two_charts():
    data = loop_reading.read()
    h, k = [loop_reading.chart(data, p) for p in "HK"]
    chart = np.vstack([X, np.zeros((3, 3), dtype=int)])
    chart[9] = chart[H] - [0, 0, 1]
    # Infer P independently via H-J-P and K via I-K.
    chart[10] = chart[9] + [0, 1, 0]
    chart[11] = chart[I] - [0, 0, 1]
    assert np.array_equal(chart[10] - chart[11], [1, 0, 0])
    for a in [h, k]:
        b = a - a[2]
        np.testing.assert_allclose(
            b @ b.T, chart @ end_map.GRAM @ chart.T, atol=1e-12, rtol=0
        )
        assert np.linalg.norm(a[H] - a[G]) == pytest.approx(1)
        assert np.linalg.norm(a[11] - a[I]) == pytest.approx(1)
        for i, j in [(G, 11), (I, H)]:
            assert np.linalg.norm(a[i] - a[j]) == pytest.approx(sqrt(2 + 2 / sqrt(5)))
        parallel = a[[H, I, 11]] - a[G]
        assert np.linalg.det(parallel @ parallel.T) == pytest.approx(
            np.linalg.det(end_map.GRAM)
        )
    rot, shift = loop_motion.align(h, k)
    np.testing.assert_allclose(h @ rot + shift, k, atol=1e-12, rtol=0)
    # Closing a cycle should detect a wrong port.
    table = data["signed_filters"]["GJK"]
    table["KI"] = table["KP"]
    with pytest.raises(ValueError, match="Last contact"):
        loop_reading.chart(data, "K")


def matrix(v):
    d = np.diag(np.array(v[:9], dtype=complex))
    d[end_tracks.TRI] = np.array(v[9:45], dtype=float) + 1j * np.array(
        v[45:], dtype=float
    )
    return d + np.triu(d, 1).conj().T


def decohere(m):
    q = m.copy()
    q[G, :] = q[:, G] = 0
    q[G, G] = m[G, G]
    return q


def prop(m, left, right):
    for j in range(left, right):
        u = STEPS[j % 5]
        m = u @ m @ u.conj().T
    return m


def through(m, last):
    chain = [m]
    for j in range(last):
        chain.append(prop(chain[-1], j, j + 1))
    return chain


def union(m):
    return (m[G, G] + m[I, I]).real


def test_exact_limits():
    result = proof.run()
    same(result, saved("loop_certificate"))
    w = result["through_53_gap_seven"]["components"]
    short = matrix(w)
    short /= np.linalg.norm(short)
    assert np.linalg.norm(short.diagonal() @ X) > 0.01
    series = through(short, 54)
    for t in range(54):
        for s in range(max(0, t - 7), t + 1):
            y = series[t] if t == s else prop(decohere(series[s]), s, t)
            assert abs(union(y)) < 1e-12
    assert (
        max(abs(union(prop(decohere(series[s]), s, 54))) for s in range(47, 54)) > 1e-6
    )
    long = result["any_horizon_gap_six"]["polynomial"]
    w = long[0] * UNIT
    for k in range(1, 5):
        a = np.linalg.matrix_power(8 * U, k)
        w += long[2 * k - 1] * (a + a.T.conj()) - 1j * long[2 * k] * (a - a.T.conj())
    w /= np.linalg.norm(w)
    assert np.linalg.norm(w @ U - U @ w) < 1e-12 and abs(np.trace(w)) < 1e-12
    assert np.linalg.norm(w.diagonal() @ X) > 1e-4
    cover = through(w, 11)
    for s in range(5):
        assert abs(union(cover[s])) < 1e-13
        assert all(
            abs(union(prop(decohere(cover[s]), s, s + d))) < 1e-12 for d in range(1, 7)
        )
    assert max(abs(union(prop(decohere(cover[s]), s, s + 7))) for s in range(5)) > 1e-6
    m = proof.Detectors(54)
    assert cert.rank(m.all(54, 7)) == 81


def test_direct_receivers():
    panel = loop_reading.read()
    control = saved("loop_controls")
    assert control["forecast_sha256"] == digest(loop_reading.PLAN)
    assert control["pulse_sha256"] == digest(loop_reading.INPUT)

    def launch(i, k=0):
        return prop(np.diag(UNIT[BIG.index(i)]), 0, k)

    v = launch("G", 1)
    probes = [
        launch("G"),
        launch("I"),
        launch("A"),
        v,
        decohere(v),
        (launch("E", 6) + launch("F", 11) + launch("H", 3)) / 3,
    ]
    alpha = 0.5 * erfc(sqrt(2))
    for j, m in enumerate(probes):
        chain = through(m, 150)
        means = []
        for t, s in panel["terminal_early"]:
            x = chain[t] if t == s else prop(decohere(chain[s]), s, t)
            means.append(alpha + (1 - 2 * alpha) * union(x))
        a = np.array([x.diagonal().real for x in chain[:31]])
        assert (
            abs(np.asarray(control["trials"][j]["arrivals"]) / 2**26 - a).max()
            < 0.00065
        )
        opposite = 0.5 + (a[:, G] - a[:, I]) * (1 - erfc(2 * sqrt(2))) / 2
        for site in "HK":
            raw = np.array(panel["unknown_preparations"][site][j]) / 2**30
            assert abs(raw - means).max() < 0.00009
            assert (
                abs(
                    np.array(control["trials"][j]["opposite"][site]) / 2**26 - opposite
                ).max()
                < 0.00065
            )
            pred = (
                np.array(saved("loop_forecast")["predictions"][site]["sites"][j]) / 1e5
            )
            assert abs(pred - a).max() < 0.0008
        if j == 0:
            np.testing.assert_allclose(
                np.diff(a @ X, axis=0)[3:6],
                [[0, 0, 0.25], [0.125, 0, 0], [0, -0.1875, 0]],
                atol=1e-14,
            )
        if j in (0, 1):
            assert union(chain[10]) == pytest.approx((9 if j == 0 else 5) / 16)
    np.testing.assert_array_equal(np.diag(v), np.diag(decohere(v)))
    assert prop(v, 0, 1)[I, I].real == pytest.approx(1)
    assert prop(decohere(v), 0, 1)[I, I].real == pytest.approx(0.5)


def test_modular_reference():
    raw = saved("loop_clock")
    for w in [0, 0.5, 1]:
        joint = visit_clock.simultaneous([Q(7, 9), Q(1, 9), Q(1, 9)], w)
        rho, _, _ = visit_clock.infer(joint)
        if w == 0.5:
            np.testing.assert_allclose(
                rho, (4 * visit_clock.EVEN + visit_clock.ODD) / 27, atol=1e-12, rtol=0
            )
        else:
            assert visit_clock.fit(rho)["departure"] > 0.1
        indices = np.arange(12)
        expected = np.vstack(
            [joint[indices, indices], np.zeros(12), joint[indices + 12, indices + 12]]
        )
        # Identify the opposite ray directly in the measured bank.
        p = visit_clock.instruments()[1][:12]
        opposite = np.argmin(np.einsum("iab,jba->ij", p, p).real, axis=1)
        expected[1] = joint[indices, opposite]
        for row in raw["at_G"].values():
            trial = np.array(row["equal_opposite_zero"][str(float(w))]) / raw["trials"]
            assert abs(trial - expected).max() < 0.0003
    inferred = loop_motion.calibration(loop_reading.read())
    for entry in inferred.values():
        lo, hi = entry["bounds"]
        assert 1.111 < lo < pi / (2 * log(4)) < hi < 1.156
        assert log(4) > log(3) and hi < pi / (2 * log(3))


def test_reproduction():
    report = loop_motion.run()
    stored = saved("loop_motion")
    for item in [report, stored]:
        coeff = item.pop("conditional_coefficients")
        assert coeff["operator_bound"] < 1e-7 and coeff["weight_bound"] < 5
    same(report, stored)
    assert report["between_receivers"]["mean_position"] < 0.000351
    assert report["between_receivers"]["mean_velocity_per_write"] < 0.000131
    for row in report["panels"].values():
        assert (
            row["velocity_singular_values"][-1]
            > 0.0533
            > report["third_velocity_error_bound"]
        )
        errors = row["maximum_held_errors"]
        assert (
            errors["location"] < 0.000218
            and errors["current"] < 0.000186
            and errors["opposite"] < 0.000182
        )
    assert (
        report["conditional_risk_bound"] < 1.3e-18
        and report["clock_sampling_bound"] < 7.2e-19
    )
