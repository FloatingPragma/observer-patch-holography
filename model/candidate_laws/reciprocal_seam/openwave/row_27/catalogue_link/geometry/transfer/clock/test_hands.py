"""Check the simultaneous clock phase without the work and response formula."""

from fractions import Fraction as Q
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer.clock import (
    read as r,
)


def receipt():
    return json.loads((r.HERE / "readings.json").read_text())


def test_receipt():
    assert r.run() == receipt()


def test_ordered_exponentials():
    # For the product with latest factor on the left, use commutators of
    # every ordered pair, then sum the two branches of the other hand.
    C, paths, sectors = r.prepare()
    c, v = np.array(C, float), np.array(paths, float)
    T = np.block([[np.eye(15) - c @ c.T / 9, c / 3], [-c.T / 3, np.eye(3)]])
    J = 18 * np.block([[np.zeros((15, 15)), c], [-c.T, np.zeros((3, 3))]])
    assert np.allclose(T @ J @ T.T, J)
    cov = r.calibration(C)
    assert np.allclose(T @ cov @ T.T, cov)
    waves = {
        k: [
            (float(a / Q(13, 40)), np.array(z, float).ravel())
            for a, z in r.src.pulse(C, k)[2]
        ]
        for k in (4, 7)
    }
    old = receipt()
    for record in old["banks"]:
        n = record["count"]
        for i in range(2):
            taps = np.array(
                [v[:, i] @ np.linalg.matrix_power(T, m)[:15] for m in range(n)]
            )
            if not len(taps):
                continue
            z = taps.sum(axis=0)
            comm = np.tril(taps @ J @ taps.T, -1).sum()
            sums = {4: 0j, 7: 0j}
            for w, field, q, pulse in sectors:
                k = 4 if w > 0 else 7
                cost = q[i] ** 2 * (n * 3 / 108 + comm / (2 * 54**2))
                noise = q[i] ** 2 * (z @ cov @ z) / (2 * 54**2)
                g = np.array(field, float).ravel()
                response = 1
                if pulse:
                    response += sum(
                        weight * (np.cos(q[i] * z @ wave / 54) - 1)
                        for weight, wave in waves[k]
                    )
                for active in (0, 1):
                    shift = g + active * q[1 - i] * v[:, 1 - i]
                    sums[k] += (
                        float(abs(w))
                        * response
                        * np.exp(-noise - 1j * (cost + q[i] * z[:15] @ shift / 54))
                        / 2
                    )
            for arm, k in [("A", 4), ("B", 7)]:
                assert abs(sums[k] - r.decode(record["arm_" + arm][i])) < 2e-9


def test_measure_between_identified_marks():
    z = receipt()["banks"]
    for station, first in enumerate((2, 1)):
        for j, at in enumerate((first, first + 3)):

            def mark(n):
                return Q(z[n]["signed_pilot_integrals"][j][station])

            assert all(mark(n) == 0 for n in range(at))
            assert abs(mark(at)) >= 1

        def phase(n):
            a, b = z[n]["from_marked_banks"]
            return a[station] - b[station]

        assert (
            abs(phase(first + 3) - phase(first) - (1 / 84 if station == 0 else 0))
            < 1.2e-8
        )


def test_lapse_control():
    C, v, sectors = r.prepare()
    # A changed electrical overlap has a different effect from even a local
    # gain change. Survey the same endpoints by two different routes.
    _, _, edges, _, D, _ = r.src.fixture()
    alt = r.path(edges, r.DETOUR)
    assert D * (alt - v[:, 0]) == r.zeros(13, 1)
    assert alt.dot(alt) == 5
    for arm in (True, False):
        obs = sum(abs(w) * q[0] ** 2 for w, g, q, _ in sectors if (w > 0) == arm)
        assert -obs / 54 == -Q(19, 540)
        assert -obs / 54 != -obs / 54 * Q(1025, 1024)
    assert not (C.T * v)[0, 1] == (C.T * v)[0, 0]
