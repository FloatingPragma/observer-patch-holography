"""Independent kernel, finite resolution and label checks."""

import numpy as np
import pytest

from . import strand_field as f
from .test_motion import same, saved


def test_deposit():
    d = f.make()
    same(d, saved("strand_field"))
    live = d["two_drives"]
    assert live["disjoint_settings"] == 120 and live["disjoint_live"] == 72
    assert live["no_echo_failures"] == 240
    assert live["max_error"] < 3e-11 < d["allowance"]["moment_total"]
    assert live["BC"]["AD"]["received"] > 0.118
    assert live["BC"]["AD"]["uncorrected"] < -0.315
    assert live["BC"]["DE"]["received"] < -0.369
    assert abs(live["BC"]["CE"]["received"]) < 1e-10
    held = d["independent"]
    assert held["max_error"] < 3.44e-7 and held["allowance"] < 2.66e-5
    assert held["positive"] == 23 and held["negative"] == 41
    assert held["controls"]["unturned"]["outside"] == 63
    assert held["least_signal_margin"] > 2.6e-5


def test_boundaries_and_node_orders():
    for square in (0, 0.26, 1.12, 5.09, 8.99):
        v, h = f.quadrature(square, 60)
        assert abs(v[-1] - square / 9) < 2e-13
        assert abs(h - np.sqrt(square) / 3) < 2e-13
        assert np.max(abs(v[:-1] - np.exp(-square * f.X / 36))) < 2e-13
    with pytest.raises(ValueError, match="Late"):
        f.quadrature(9, 32)
    with pytest.raises(ValueError, match="self"):
        f.quadrature(0.1, 32)


def test_electric_sign_and_unseen_assignment():
    pilot = saved("free_pair")
    j = f.source(pilot)
    bank, echo = f.surface(pilot, 36)
    response, base = f.moment(bank, echo, j)
    opposite, _ = f.moment(bank, echo, -2 * j / 3)
    assert np.max(abs(opposite + 2 * response / 3)) < 6e-11
    assert np.max(abs(response[j == 0])) == 0
    assert set(j) == {0, 1, -1, 1 / 3, -1 / 3, 2 / 3, -2 / 3}
    # An actual reversal of the weak roles at BC doubles the absolute
    # local flux and reverses the sign. Swapping the detector roles
    # alone must have no effect.
    bc, cb = [f.track.PAIRS.index(q) for q in ((1, 2), (2, 1))]
    assert np.max(abs(response[cb] + 2 * response[bc])) < 8e-11
    reversed_order = [f.track.PAIRS.index((b, a)) for a, b in f.track.PAIRS]
    assert np.max(abs(response - response[:, reversed_order])) < 4e-11
    assert (
        base[bc, f.track.PAIRS.index((0, 3))]
        < 0
        < response[bc, f.track.PAIRS.index((0, 3))]
    )
    assert abs(base - response).max() > 0.1
    assert set(np.flatnonzero(j == 0)) == set(
        np.flatnonzero(np.isin(f.WORDS[:, 0], [0, 4]))
    )
    bank[0, 1] = 0
    with pytest.raises(ValueError, match="Missing reference"):
        f.moment(bank, echo, j)


def test_independent_geometry_and_shifted_gain():
    # A different five-point patch and new unequal gains, no registered
    # offsets at the decoder. It must work off the calibration table.
    xy = np.array([[0, 0], [0.55, 0.2], [1.6, 0.7], [0.8, 1.3], [2, 0.05]])
    pilot = {"signed_pilots": np.pad(2 * np.diff(xy, axis=0), ((0, 0), (0, 10)))}
    xyz = np.array(
        [
            np.r_[(xy[i] + xy[j]) / 2, np.linalg.norm(xy[i] - xy[j]) / 2]
            for i, j in f.WORDS
        ]
    )
    q = np.square(xyz[:, None] - xyz).sum(-1)
    bank, echo = f.surface(pilot, 48, True)
    j = np.cos(np.arange(20))
    contrast, _ = f.moment(bank, echo, j)
    probe, _ = f.relay(bank, echo, j)
    assert np.max(abs(contrast - j[:, None] * (1 - q))) < 1e-9
    assert np.max(abs(f.simultaneous(probe) - j[:, None] * 9 / (9 + q))) < 1e-9
    # Bad registration can be detected without distances at the receiver.
    wrong, _ = f.moment(bank, echo[::-1], j)
    assert np.max(abs(wrong - contrast)) > 0.2


def test_error_margin_on_modified_readings(monkeypatch):
    pilot = saved("free_pair")
    j = f.source(pilot)
    bank, echo = f.surface(pilot, 48)
    baseline, _ = f.moment(bank, echo, j)
    ordered, _ = f.relay(bank, echo, j)
    eta = f.ERROR
    perturbed = np.clip(echo + eta * np.where(np.eye(5, k=1), 1, -1), 0, 1)

    def bias(x):
        return x + np.where(x > 0.25, eta, -eta)

    monkeypatch.setattr(f, "quantize", bias)
    changed, _ = f.moment(bank, perturbed, j)
    alternate, _ = f.relay(bank, perturbed, j)
    assert 0 < abs(changed - baseline).max() < f.allowances()["moment_total"]
    assert (
        0
        < abs(f.simultaneous(alternate - ordered)).max()
        < f.allowances()["integrated_total"]
    )


def test_cross_traces_are_not_sufficient():
    # Flex the two paired apertures, holding all four planar paths fixed.
    values = []
    frames = []
    for u in (np.sqrt(0.5), 1 / 3):
        v = np.sqrt(2 - u * u)
        rows = np.array([[u, 0], [-u, 0], [0, v], [0, -v], [1.26, 1]])
        pilot = {"signed_pilots": np.pad(2 * np.diff(rows, axis=0), ((0, 0), (0, 10)))}
        signals, echo = f.surface(pilot, 48)
        frames.append(signals[:2, 2:4])
        answer, _ = f.moment(signals, echo, np.ones(20))
        receiver = f.track.PAIRS.index((2, 3))
        values.append(answer[0, receiver])
    assert abs(frames[0] - frames[1]).max() < 1e-12
    assert values[0] > 0.73 and values[1] < -0.08
