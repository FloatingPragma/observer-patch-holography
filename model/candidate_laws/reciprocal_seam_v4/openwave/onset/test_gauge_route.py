"""Independent analytic transfer, full booked response and late purity checks."""

from pathlib import Path
import json

import numpy as np

from ... import cell, delivery
from ...runner import check
from . import gauge_route as m


def closed():
    """Direct scalar formula including the four parked prices per orientation."""
    labels = np.array([1, 1, 1, 0, -3])
    rates = np.array([23, 23, 23, 14, 14]) / 108
    g = np.pi / 4
    bias = labels**2 / 216
    omega = np.hypot(g, bias)
    h = np.sin(omega) / omega
    a = np.cos(omega) + 1j * bias * h
    b = 1j * g * h
    u = np.array([[a, b], [b, a.conj()]]) * np.exp(-1j * (g + bias + rates))
    return u.transpose(2, 0, 1)


def close(x, y, tol=2e-13):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def test_original_and_inverse():
    data = m.read()
    check(data, json.loads(Path(m.__file__).with_suffix(".json").read_bytes()))
    target = closed()
    close(target, m.columns())
    a, b = target[:, :, 0].T
    arrival = np.linalg.matrix_power(target, 2)[:, 1, 0]
    close(m.inverse(a, b, arrival), target)
    for arm, component in zip(("A1", "B1", "B2"), (a, b, arrival), strict=True):
        row = data["registered"][arm]
        close(abs(component) ** 2, row["sharp"])
        close(np.mean(abs(component)) ** 2, row["plus"])
    close(abs(arrival[3]) ** 2, 1.0)
    close(abs(a[3]) ** 2, 0.5)
    # A common phase and a rephasing of position B leave every test invariant.
    for theta, psi in ((0.64, -0.9), (-1.3, 1.7)):
        w = np.diag([1.0, np.exp(1j * psi)])
        rotated = np.exp(1j * theta) * w @ target @ w.conj().T
        check(m.panel(rotated[None], target), data["registered"])


def test_unused_column_against_stationary_loss():
    target = closed()
    control = m.rival(target)
    for ks in (target[None], control):
        v = ks.transpose(1, 0, 2, 3).reshape(5, -1, 2)
        for channel in v:
            close(channel.conj().T @ channel, np.eye(2))
        p = abs(v[:, 1, 0]) ** 2
        r = (abs(v[:, ::2, 1]) ** 2).sum(axis=1)
        leak = (abs(v[:, 2:, 1]) ** 2).sum(axis=1)
        close(r - p, (1 - p) * leak)
    # Full projection on the real-plus held setting, including failures.
    phase = target[:, 0, 0].conj() / abs(target[:, 0, 0])
    basis = np.diag(phase.conj()).reshape(25) / np.sqrt(5)
    incoming = np.diag(control[0, :, 0, 0]).reshape(25) / np.sqrt(5)
    noisy_pass = abs(np.vdot(basis, incoming)) ** 2
    close(noisy_pass, 0.49987084893946426)
    assert np.mean(abs(target[:, 0, 0])) ** 2 - noisy_pass > 0.00019
    # Revealing all input labels erases the cross terms in the held sum.
    assert np.mean(abs(control[0, :, 0, 0]) ** 2) / 5 < 0.101


def test_same_booked_detector_for_every_trial():
    target = closed()
    k = m.rival(target)
    # Direct sums of Kraus histories with a first A input.
    arrivals = np.stack([(u @ v)[:, 1, 0] for u in k for v in k])
    ref = np.linalg.matrix_power(target, 2)[:, 1, 0]
    close(arrivals[0], ref)
    close(arrivals[1:], 0)
    charts, trials = delivery.operator_state_tables()
    raw = trials @ np.array(charts)[:, None]
    corrected = np.array(charts).conj().transpose(0, 2, 1)[:, None] @ raw
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    p = min(abs(ref) ** 2)
    assert p > 0.997
    tables = np.stack(
        [
            delivery.detect(t, arrivals[0] * np.sqrt(p) / ref, blades)
            for t in (raw, corrected)
        ],
        axis=-1,
    )
    assert tables.size == 904320
    close(tables, p * delivery.parent())
    assert delivery.strengths(tables[30])["rank"] == [9, 10, 12]


def test_private_label_and_late_local_comparisons():
    target = closed()
    for ks in (target[None], m.rival(target)):
        # Evolution on addresses tensored with the private input.
        lifted = np.array([np.kron(k[1], np.eye(2)) for k in ks])
        process = sum(np.kron(u, u.conj()) for u in lifted)
        data = m.series(ks)
        for vector in ((1, 0), (0, 1), (1, 1), (1, -1)):
            z = np.array(vector) / np.linalg.norm(vector)
            init = np.kron(np.diag([1, 0]), np.outer(z, z))
            recovered = np.kron(np.eye(2), np.outer(z, z))
            for row in data["reports"]:
                density = (
                    np.linalg.matrix_power(process, row["count"]) @ init.ravel()
                ).reshape(4, 4)
                close(np.trace(recovered @ density), 1.0, 2e-11)
                location = np.trace(density.reshape(2, 2, 2, 2), axis1=1, axis2=3)
                close(abs(location[0, 1]), row["contrast"], 2e-11)
                close(location[1, 1], row["arrival"], 2e-11)
                close((1 - np.trace(location @ location)) / 2, row["equal_age"], 2e-11)
    clean = m.series(target[None])
    dirty = m.series(m.rival(target))
    assert clean["adjacent_min"] > 0.35355
    assert abs(clean["reports"][-1]["equal_age"]) < 2e-11
    assert dirty["reports"][-1]["equal_age"] > 0.06
    # A persistent counter can pass both short tests and then stop the transfer.
    after_two = np.linalg.matrix_power(target[1], 2)[:, 0]
    assert abs(after_two[1]) ** 2 > 0.999
    at_three = next(r for r in clean["reports"] if r["count"] == 3)
    assert at_three["arrival"] < 0.51
