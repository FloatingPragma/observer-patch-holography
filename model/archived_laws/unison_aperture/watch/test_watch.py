"""An analytic solution of the meter and independent release comparisons."""

from collections import Counter
import math
import numpy as np
import pytest

from ...unison import observer
from ...unison_loom.circuit_work.release import compare
from ..stop import law as brake
from ..inverse import Band
from . import bridge, law, read


def test_exact_propagation():
    rng = np.random.default_rng(1160)
    A = np.diag(np.sqrt([0.37, 0.13])).astype(complex)
    sensor = bridge.pair(A)
    mirror = sensor.copy()
    expected = 1 + 0j
    c = abs(np.linalg.det(A))
    e = np.eye(2)[:, 0]
    for k in range(32):
        T = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))[0]
        if k % 4 == 0:
            T = np.eye(2)[::-1]
            bridge.turn(sensor)
        else:
            bridge.turn(sensor, T)
        bridge.turn(mirror, T)
        A = T @ A
        r = np.exp(rng.uniform(-0.45, 0.45))
        gain = np.array([r, 1 / r])
        h = np.sqrt(gain)[:, None] * A
        u, v = np.sum(abs(h) ** 2, axis=1)
        t = rng.random()
        d = t * (u - v) / (u + v)
        bridge.run(sensor, A, t, d, gain, False)
        bridge.run(mirror, A, t, d, gain, True)
        expected *= np.exp(2j * c * t / (u + v))
        A = gain[:, None] * A
        np.testing.assert_allclose(sensor, mirror, atol=2e-12)
        np.testing.assert_allclose(sensor[0], expected * A[:, 0], atol=2e-12)
        np.testing.assert_allclose(
            sensor[1], 1j * expected * c * np.linalg.solve(A.conj().T, e), atol=2e-12
        )
        assert complex(*bridge.read(sensor, A)[:2]) == pytest.approx(expected)


def test_spectral_resolution():
    assert read.spectrometer(Band(1), Band(-0.1, 0.1)) is None
    assert read.spectrometer(Band(0.1, 0.2), Band(1)) is None
    assert read.spectrometer(Band(0.125), Band(0.5)).admits(0.5)


def test_dark_and_wrong_visibility():
    assert read.observed([0.001, 0], [1, 0], True) is None
    with pytest.raises(ArithmeticError, match="visibility"):
        read.observed([0.001, 0], [1, 0], False)
    assert read.observed([0, 1], [-1, 0], False).admits(np.pi / 2)


@pytest.mark.parametrize(
    "name,arm,mass", [("spindle", "aligned", math.sqrt(3) / 4), ("loom", "axial", 0.5)]
)
def test_comparator(name, arm, mass):
    original = law.trial(name, 1, 63192, arm)
    checked = law.trial(name, 1, 63192, arm, reverse=True)
    compare(original, checked, hands=True)
    # Dropping the extra readings must give the same physical brake records.
    uninstrumented = brake.trial(name, 1, 63192, arm)
    np.testing.assert_array_equal(
        original[1]["lab"][:, :, :-12], uninstrumented[1]["lab"]
    )
    info, tape = observer.delivered(*original, who=0, corner_bundle=True)[:2]
    remote = observer.delivered(*checked, who=79, corner_bundle=True)[:2]
    outcome = read.read(info, tape, name, arm)[0]
    assert outcome == read.read(*remote, name, arm)[0]
    counts = outcome["counts"]
    assert counts["move_coupled"] == counts["move_coupled_match"] > 200
    assert counts["move_coupled_plus"] > 0 and counts["move_coupled_minus"] > 0
    assert counts["hold_coupled_match"] == counts["hold_coupled"] > 0
    assert counts.get("hold_coupled_rate_one", 0) == (
        counts["hold_coupled"] if arm == "aligned" else 0
    )
    assert counts["move_diagonal_dark"] > 0
    for label in ("move_coupled", "hold_coupled"):
        assert Band(*outcome["intervals"][label]).admits(mass)
    l, h = outcome["intervals"]["move_diagonal"]
    assert l > h
    primary = outcome["forecasts"]["coupled"]["counts"]
    assert primary["issue"] == primary["hit"] == primary["complete"] > 0
    # Mask all previous fields except the measured analyzer, occupation
    # and share. An early forecast sees no powers, clock or extra turn tags.
    report = outcome["forecasts"]["coupled"]["example"]
    _, data = read.records(info, tape, law.WIDTH)
    edges, _, near, marks, *_ = data
    i = report["home"]
    (s,) = np.flatnonzero(marks[:, i] == report["mark"])
    pair = tuple(sorted(report["edge"]))
    previous = np.full_like(edges[s], np.nan)
    keys = [6, 7, 8, 10, 16]
    previous[:, :, keys] = edges[s][:, :, keys]
    item = {"q": report["charge"], "coupled_m": report["weight"]}
    pending = read.prediction(
        item,
        previous,
        edges[s + 1, :, :, 14],
        edges[s + 1, :, :, 17:],
        near,
        pair,
        "coupled",
        Counter(),
    )
    forecast, predicted = pending
    assert predicted.values() == report["predicted"]
    assert list(map(int, forecast[:2])) == report["edge"]
    assert forecast[2] == report["to"]
    assert (forecast[5] if forecast[2] is not None else forecast[4]).values() == report[
        "fraction"
    ]
    broken = tape["lab"].copy()
    broken[-1, 0, -12] += 2000
    with pytest.raises(ArithmeticError, match="both"):
        read.read(info, dict(tape, lab=broken), name, arm)
