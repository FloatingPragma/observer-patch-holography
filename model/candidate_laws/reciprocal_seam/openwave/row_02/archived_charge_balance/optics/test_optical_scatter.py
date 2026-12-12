"""Verify the charged contact in an independently truncated oscillator number basis."""

from fractions import Fraction
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.linalg import expm


from model.candidate_laws.reciprocal_seam.openwave.row_02.archived_charge_balance.optics import (
    optical_scatter as scattering,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "charged-scattering.json").read_text())


def fock_response(size, mode, polarity):
    """Iterate tensor-product displacements on wave amplitudes, retaining the two endpoints."""
    room = scattering.calibrated_room()
    sharp = DATA["native"]["charged"]
    flux, after = [
        np.array([float(Fraction(z)) for z in sharp[col]])
        for col in ("before", "after")
    ]
    incidence = room.C
    before_a = np.linalg.lstsq(incidence, flux, rcond=None)[0]
    after_a = np.linalg.lstsq(incidence, after, rcond=None)[0]
    initial = room.coords(before_a, np.zeros(3))
    initial[mode] += polarity * scattering.DRIVE
    kick = room.coords(after_a - before_a, np.zeros(3))
    self_before = flux - incidence @ before_a
    self_after = after - incidence @ after_a
    delta = (
        scattering.sender.H
        / (2 * scattering.sender.KAPPA)
        * (self_after @ self_after - self_before @ self_before)
    )
    n = np.arange(size)
    sqrt_fac = np.array([factorial(i) ** 0.5 for i in n])
    start = [np.exp(-abs(z) ** 2 / 2) * z**n / sqrt_fac for z in initial]
    home = np.einsum("i,j,k->ijk", *start)
    away = np.zeros_like(home)
    create = np.diag(np.sqrt(n[1:]), -1)
    displacements = [expm(z * create - z.conjugate() * create.T) for z in kick]

    def shift(v, reverse):
        for axis, m in enumerate(displacements):
            u = m.conj().T if reverse else m
            v = np.moveaxis(np.tensordot(u, v, axes=([1], [axis])), 0, axis)
        return v

    rotate = np.einsum("i,j,k->ijk", *(z**n for z in room.phase))
    c, s = np.cos(np.pi / 8), 1j * np.sin(np.pi / 8)
    for _ in range(scattering.EXPOSURES):
        home, away = rotate * (c * home + s * shift(away, True)), rotate * np.exp(
            -1j * delta
        ) * (c * away + s * shift(home, False))
    density = abs(home) ** 2 + abs(away) ** 2
    total = [
        np.dot(n, density.sum(axis=tuple(j for j in range(3) if j != i)))
        for i in range(3)
    ]
    return total, (home, away), (self_before, self_after)


def test_fock_propagator_resolves_charge_response():
    for mode in (0, 2):
        bank = DATA["trials"][f"live/{mode}"]["signed_drives"]
        for trial in bank:
            written = trial["modal_counts"] + [trial["away"]]
            for size, tolerance in [(12, 1.0e-5), (18, 4.0e-10)]:
                modes, (_, away), _ = fock_response(size, mode, trial["polarity"])
                np.testing.assert_allclose(
                    modes + [np.vdot(away, away).real], written, atol=tolerance, rtol=0
                )


def test_joint_electric_readings_at_each_endpoint():
    # Apply the electric operator itself in the number basis, including its
    # longitudinal offset. A wrong electrode sign cancels from mode occupations.
    size = 20
    trial = DATA["trials"]["live/0"]["signed_drives"][1]
    assert trial["polarity"] == 1
    _, endpoints, static = fock_response(size, 0, 1)
    room, chart = scattering.calibrated_room(), scattering.sender.load_chart()
    lower = np.diag(np.sqrt(np.arange(1, size)), 1)
    quadrature = lower + lower.T
    for (u, v), tap in zip(scattering.TAPS, trial["endpoint_records"], strict=True):
        assert tap["edge"] == [u, v]
        seam = chart.edges.index(tuple(sorted((u, v))))
        orientation = 1 if u < v else -1
        gains = orientation * (room.C[seam] @ room.V) * np.sqrt(scattering.sender.KAPPA / (2 * room.nu))
        for word, (state, offset, reading) in enumerate(
            zip(endpoints, static, tap["raw_joint_at_release"], strict=True)
        ):
            assert reading["word"] == word
            electric_state = orientation * offset[seam] * state
            for axis, gain in enumerate(gains):
                component = np.tensordot(quadrature, state, axes=([1], [axis]))
                electric_state += gain * np.moveaxis(component, 0, axis)
            actual = [np.vdot(state, electric_state).real, np.vdot(electric_state, electric_state).real]
            expected = [reading["raw_flux_joint_at_release"], reading["raw_flux_squared_joint_at_release"]]
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)


def test_ports_and_reference():
    for m in (0, 2):
        for key in ("closed", "empty"):
            b = DATA["trials"][f"{key}/{m}"]
            expected = np.zeros(3)
            expected[m] = scattering.DRIVE**2
            assert np.all(np.asarray(b["finite_resolution_lo"]) <= expected)
            assert np.all(np.asarray(b["finite_resolution_hi"]) >= expected)
    low = DATA["trials"]["live/0"]
    high = DATA["trials"]["live/2"]
    assert np.min(np.array(low["finite_resolution_lo"])[:, 2]) > 7.0e-5
    assert np.max(np.array(high["finite_resolution_hi"])[:, 0]) < -0.00227
