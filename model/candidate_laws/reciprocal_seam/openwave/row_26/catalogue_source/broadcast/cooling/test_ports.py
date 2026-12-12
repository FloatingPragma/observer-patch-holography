"""Independent full-generator and order readouts for the commissioned colour gate."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.cooling import (
    ports as p,
)


def test_receipt_and_matching_meter():
    record = p.run()
    assert p.read.m.matches(p.HERE / "ports.json", record)
    # The original lower at B is deliberately absent. A potential reference
    # has a stationary signed offset, even on one of the old exterior seams.
    radio = json.loads((p.read.HERE / "readings.json").read_bytes())
    assert (
        record["broadcast_sha256"]
        == sha256((p.read.HERE / "readings.json").read_bytes()).hexdigest()
    )
    for i, case in enumerate(record["cases"]):
        src = radio["cases"][i]
        centre = case["centre_contacts"][0][0]
        a, _, _, b, *_ = src["receiver"]
        assert int(b == centre) - int(a == centre) == (-1, 0)[i]
        assert case["odd_norm_squared"] == (14, 12)[i]
        assert case["common_norm_squared"] == (10, 12)[i]
    panels = json.loads(p.PANEL.read_bytes())["cases"]
    for i, panel in enumerate(panels):
        case = record["cases"][i]
        panel["pilot_rim"][0] = case["centre_contacts"][0][0]
        with pytest.raises(AssertionError):
            p.calibrate(record["sample"], i, panel, case["helper"])


def test_native_ports():
    # Build the full five-dimensional Hermitian generators before exponentiating.
    v, w = p.meter.frames()
    sx = np.array([[0, 1], [1, 0]])
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1, -1])
    generators = []
    for axis, weak in zip(v, w, strict=True):
        col = np.eye(3) - np.outer(axis, axis) - 1j * np.cross(axis, np.eye(3)).T
        spin = np.eye(2) + weak[0] * sx + weak[1] * sy + weak[2] * sz
        generators.append(block_diag(col, -spin) / 2)

    def pulse(k, angle):
        near = expm(1j * angle * generators[k])
        far = expm(1j * angle * generators[{0: 3, 1: 2, 11: 8}[k]])
        return far @ near

    basis, sign, y, r, (X, Y, Z) = p.controls()
    for calc, actual in (
        (pulse(0, np.pi), sign),
        (pulse(1, p.ANGLE), y),
        (pulse(0, np.pi / 2) @ pulse(1, p.ANGLE), r),
    ):
        p.check(calc[:3, :3], actual[:3, :3])
        p.check(calc[3:, 3:], actual[3, 3] * np.eye(2))
    (first, second), red = p.prepare()
    p.check((pulse(11, second) @ pulse(0, first))[:3, 2], red)
    start = r[:3, :3] @ red
    p.check((basis @ Z @ basis.T) @ start, start)
    p.check(X @ Y, 1j * Z)
    # A single standard port exposure instead of the calibrated angle
    # makes the axes fail the anticommutation test.
    bad = basis.T @ pulse(1, np.pi / 6)[:3, :3] @ basis
    bad_y = bad @ X @ bad.conj().T
    assert np.linalg.norm(X @ bad_y + bad_y @ X) > 2.5


def test_full_phase_and_inverse():
    basis, d, _, _, _ = p.controls()
    start = np.vstack([basis, np.zeros_like(basis)])
    for angle in (0, 0.63, -1.9):
        link = np.exp(1j * angle)
        swap = np.kron([[0, np.conj(link)], [link, 0]], np.eye(3))
        h = expm(-1j * np.pi / 4 * (np.eye(6) - swap))
        select = h @ d @ h @ d
        p.check(
            select @ start, np.vstack([-1j * basis @ p.P[0], link * basis @ p.P[1]])
        )
        p.check(select.conj().T @ select @ start, start)
        # Reapplying selection fails even for a zero circulation.
        p.check(select @ select @ start, start @ np.diag([-1, 1]))
        # Dropping the weak upper phase interchanges the two records.
        wrong = d.copy()
        wrong[3:, 3:] = np.eye(3)
        read = h @ wrong @ h @ wrong @ start
        p.check(read.conj().T @ p.ORDERS[0] @ read, p.P[1])
