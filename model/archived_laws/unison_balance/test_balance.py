"""Check the charge rule, observer mask, two estimates and their failures."""

from collections import Counter
import math
from mpmath import mp
import numpy as np
import pytest

from ..unison import observer
from ..chime import ports
from .carrier import (
    POLAR,
    SCALE,
    SIZE,
    detector,
    encode,
    lift,
    observed,
    pilots,
    reflect,
    response,
)
from .instruments import Reader, forecast, interval, photon, rotation, solve
from .law import trial
from .measure import analyze, field, segments, score


def exterior(x, y):
    return x[0] * y[1] - x[1] * y[0]


@pytest.mark.parametrize("degenerate", [False, True])
def test_contact_saves_both_comparisons(degenerate):
    rng = np.random.default_rng(132)
    with mp.workdps(80):
        a, b, c = lift(rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2)))
        if degenerate:
            b = a.copy()
            c = -a
        x, w = reflect(a, b, c, False)
        z, t = reflect(a, b, c, True)
        tol = mp.mpf("1e-70")
        assert max(abs(z - x)) < tol and max(abs(t - w)) < tol
        assert abs(exterior(x, b) - exterior(a, b)) < tol
        assert abs(exterior(w, b) - exterior(c, b)) < tol
        x0, w0 = reflect(x, b, w, True)
        assert max(abs(x0 - a)) < tol and max(abs(w0 - c)) < tol
        start = np.array([a, c], complex).T
        end = np.array([x, w], complex).T
        np.testing.assert_allclose(
            start @ start.conj().T, end @ end.conj().T, atol=2e-14
        )
        if degenerate:
            assert list(x) == list(a) and list(w) == list(c)


def test_reciprocal_and_blind():
    rng = np.random.default_rng(19)
    for k in (0, 1, 5):
        for _ in range(10):
            u = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))[0]
            x = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            p = response(x, u, k, False)
            assert 0 <= p <= 1
            assert p == pytest.approx(response(x, u, k, True), abs=1e-13)
            assert 1 - p == pytest.approx(
                response(x @ u.T, u.conj().T, k, True), abs=1e-13
            )
            assert response(x, ports.pulse(k, 0.32)[3:, 3:], k, False) == pytest.approx(
                0.5
            )
    assert response(np.zeros((2, 2)), u, 0, False) == 0.5


def test_free_turn_is_invisible_to_power():
    a, b, w = POLAR[[1, 4, 0]]
    first = np.array([a, b])
    different = np.exp(0.29j) * first
    with mp.workdps(50):
        out = []
        for x, y in (first, different):
            u, v = reflect(*lift(np.stack((x, y, w))), False)
            out.append(np.array([u, v], complex))
    np.testing.assert_allclose(out[1][0], np.exp(0.29j) * out[0][0], atol=1e-13)
    np.testing.assert_allclose(out[1][1], out[0][1], atol=1e-13)
    assert not np.array_equal(observed(first, 1), observed(different, 1))


def test_reader_rejects_bad_pilots_and_counters():
    raw = encode(pilots(np.eye(2))) / SCALE
    np.testing.assert_allclose(rotation(raw), np.eye(3), atol=1e-5)
    raw[-1] = 0
    with pytest.raises(ValueError, match="extra pilot"):
        rotation(raw)
    vals = detector(POLAR[3])
    vals[4] += 0.005
    with pytest.raises(ValueError, match="extra polarizer"):
        photon(vals)
    with pytest.raises(ValueError, match="overflow"):
        encode(np.array([1e10]))
    assert solve([(np.array([1.0, 0, 0, 0]), 2, 0.0, 0.0)] * 8) is None
    assert forecast(None, np.ones(3)) == (0.5, 1.0)
    assert interval(np.ones(4), 0) == [-2.0, -2.0]


def test_primary_statistic_is_one_prediction():
    # The binary and analogue likelihoods cannot be multiplied together.
    report = Counter()
    score(report, "gate", 0.75, 0.5, 0.5, True)
    assert report["gate_analog"] == pytest.approx(0.125)
    assert 0 < report["gate_move"] < math.log(2)
    assert len(report) == 2


@pytest.fixture(scope="module")
def assembly():
    return trial("spindle", 1, 6092, "balance")


def test_two_receivers_and_reverse_replay(assembly):
    again = trial("spindle", 1, 6092, "balance", reverse=True)
    assert again[0] == assembly[0]
    for a, b in zip(assembly[1:], again[1:], strict=True):
        for k in a:
            np.testing.assert_array_equal(a[k], b[k])
    reports = []
    for person in (0, 79):
        rec, table, _, receipt = observer.delivered(
            *assembly, who=person, corner_bundle=True
        )
        assert "seed" not in rec
        stats = analyze(rec, table)
        assert stats["both"] > 0 and stats["moves"] > 0 and stats["cross"] > 0
        assert stats["raw_fail"] == stats["cross"]
        assert field(rec, table)["expected"] > 0
        reports.append((stats, receipt["active_sha256"]))
    assert reports[0] == reports[1]


def test_original_offers_still_available(assembly):
    ref = trial("spindle", 1, 6092, "fair", reverse=True)
    assert ref[0]["initial_loads"] == assembly[0]["initial_loads"]
    assert ref[0]["records_sha256"] != assembly[0]["records_sha256"]
    assert ref[0]["strict_repairs"] == assembly[0]["strict_repairs"]
    with pytest.raises(ValueError, match="unknown"):
        trial("loom", 1, 6092, "unknown")


def test_pulse_estimate_cannot_see_moving_meter(assembly):
    info, tape = assembly[:2]
    count = 0
    for _, _, events, terminal in segments(info, tape["lab"]):
        reader = Reader()
        for row, *_ in events:
            if row[0] // 3 % 3 == 1:
                reader.cross(row[2:28] / SCALE)
        if reader.fit and terminal is not None:
            count += 1
            reader.verify_release(terminal[2:28] / SCALE)
            with pytest.raises(ValueError, match="release"):
                reader.verify_release(np.zeros(26))
    assert count > 0


def test_committed_meter(assembly):
    info, tape, signs = assembly
    lab = tape["lab"].copy()
    lab[0, 0, SIZE - 1] += 1
    with pytest.raises(ValueError, match="broken active"):
        observer.delivered(info, dict(tape, lab=lab), signs, who=0, corner_bundle=True)


def test_consent_at_opening():
    sample = trial("spindle", 0, 23, "balance")
    rec, table, _, _ = observer.delivered(*sample, who=0, corner_bundle=True)
    assert rec["passes"] == 0
    assert not analyze(rec, table)
    assert field(rec, table)["visits"] == 0


def test_scale_labels_never_force_a_match():
    from .instruments import classify

    assert classify([0.0, 0.0]) == "parallel"
    assert classify([1.0, 1.2]) == "acute"
    assert classify([2.0, 2.0]) == "outside"
    assert classify([0.0, 4.0]) == "ambiguous"


def test_outgoing_power_is_hidden():
    from .recoil import predict, mask

    projections = detector(POLAR[1])[1:]
    direction = mask(projections)
    np.testing.assert_array_equal(direction, mask(23 * projections))
    # A balanced input at rest and a reverse exit require a returning half unit.
    h = (np.array([2.0, 0, 0, 0]), 0.0)
    v, r = predict(h, detector(POLAR[ports.OPPOSITE[1]]), direction)
    assert abs(v - 0.5) < r < 0.01
    assert predict(h, detector(POLAR[1]), mask(np.zeros(4))) is None
