"""One-sector sign calibration, spectator readout and a false raw allocation."""

import json
import numpy as np

from . import odd_marks as m
from .history_check import compare
from .test_contact_clock import native, DIGITS


def test_calibrations_and_change():
    data = json.loads(m.OUT.read_bytes())
    compare(m.read(), data, ("odd", "joint", "marked_odd"))
    r = data["trials"]
    for j in range(6):
        assert r[f"bright_{j}"]["odd"][j] == m.UNIT
        assert r["identity"]["odd"][j] == m.UNIT // 5
    p, q = r["plus"], r["minus"]
    assert np.array_equal(
        np.array(p["odd"]) - q["odd"], m.UNIT // 10 * np.array([0, 1, 2, 1, 0, 0])
    )
    assert p["joint"][0][1] == [1350000000, 450000000]
    assert q["joint"][0][1] == [1650000000, 550000000]
    assert p["marked_odd"][0][1] == q["marked_odd"][0][1] == 0


def test_native_marker_and_independent_spectator():
    # Read 481 before A. Its mark commutes with both readings on
    # 291/290 in the isolated assay. Even a full A cannot transmit
    # the other contact's decision to this detector.
    gate = native()[0]
    sites = m.d.POSITIONS
    a = m.d.marker(m.d.t.j.prepare()[2])[0]
    reports = json.loads(m.OUT.read_bytes())["trials"]
    k = np.arange(3)
    rays = np.vstack(
        [np.eye(3)]
        + [np.exp(2j * np.pi * (h * k**2 + np.outer(k, k)) / 3) / np.sqrt(3) for h in k]
    )
    keep = DIGITS[2, sites] == 1
    effect = np.zeros((5, 5), complex)
    for r in rays:
        projection = np.kron(np.outer(r, r.conj()), np.eye(81))
        returned = gate @ projection[:, sites]
        changed = returned - projection @ returned
        effect += changed.conj().T @ changed / 4
    for name, rho in zip(("plus", "minus"), m.d.stationary(a), strict=True):
        output = []
        for mask in (~keep, keep):
            trial = mask[:, None] * rho * mask
            changed = np.trace(effect @ trial).real
            output.append([trial.trace().real - changed, changed])
        assert (
            abs(np.array(output) - np.array(reports[name]["joint"][0]) / m.UNIT).max()
            < 1e-13
        )


def test_six_marker_effects_and_refinement():
    # Local T on each selected contact followed by the full sign basis.
    eye = np.eye(243)
    grid = np.arange(243).reshape((3,) * 5)
    odd = [(eye - eye[grid.swapaxes(i, i + 1).ravel()]) / 2 for i in range(4)]
    for (link, prior), (_, vec) in zip(m.SLOTS, m.temporary(), strict=True):
        v = eye[:, m.d.POSITIONS]
        if prior is not None:
            v = v - (1 + 1j) * (odd[prior] @ v)
        op = v.conj().T @ odd[link] @ v
        assert np.linalg.matrix_rank(op) == 1
        assert abs(op - np.outer(vec, vec.conj())).max() < 1e-13
        assert np.array_equal(op @ op, op)
        # An alternative allocation with the same mean on I/5 but a
        # different bright result must fail the calibration.
        fake = (np.eye(5) - op) / 4
        assert fake.trace() == op.trace() and np.trace(op @ fake) == 0
