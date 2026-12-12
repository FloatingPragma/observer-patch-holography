"""Independent field, launch, aperture, station-filter and sensitivity controls."""

import json
from fractions import Fraction as Q
from itertools import product

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry import (
    read,
)


def test_replay():
    assert read.r.m.matches(read.HERE / "readings.json", read.run())


def test_closure():
    # A full history of length three after removing the common leading delay.
    # Higher lags are irrelevant to degree two.
    def mul(*filters):
        taps = [Q(1), Q(0), Q(0)]
        for filt in filters:
            taps = [sum(taps[i] * filt[n - i] for i in range(n + 1)) for n in range(3)]
        return taps

    def no_endpoint_error(t, filters, j, k, plant):
        a, b, p, g = filters
        paths = [
            [Q(13, 114), -3, 2 + t * (j / 171 + plant)],
            [-Q(1, 19), 2, 4 + t * j / 171],
            [-Q(4, 57), -8, -3 + t * k / 171],
            [-Q(4, 57), 1, -2 + t * k / 171],
        ]
        ap, bp, ag, bg = [
            mul(y, z, x)
            for x, y, z in zip(paths, [a, b, a, b], [p, p, g, g], strict=True)
        ]
        return mul(ap, bg), mul(ag, bp)

    def result(j, k, plant):
        baseline = no_endpoint_error(
            0, [[v, -3 * v, 9] for v in [2, -1, 4, 7]], j, k, plant
        )
        strict = no_endpoint_error(1, [[v, -1, 2] for v in [3, 9, 2, -5]], j, k, plant)
        x, y = mul(strict[0], baseline[1]), mul(strict[1], baseline[0])
        assert x[:2] == y[:2] and x[0] != 0
        return (x[2] - y[2]) / x[0]

    for j, k in product((Q(0), Q(1, 10**10), Q(-7, 3)), repeat=2):
        assert result(j, k, Q(0)) == Q(19, 117) * j
        bump = Q(1, 10**12)
        assert result(j, k, bump) - Q(19, 117) * j == Q(114, 13) * bump


def test_exchanges_and_passive_taps():
    # One finite compression for a direct matrix check. The receipt's
    # coefficient enclosures come from the full spectral moment bounds.
    r = read.r
    _, p, C, f, g, _, _ = list(r.panels())[1]
    marker = json.loads((read.marker.HERE / "readings.json").read_bytes())
    account = json.loads((read.HERE / "readings.json").read_bytes())
    L = (C * (6 / np.array(p["corners"]))) @ C.T
    ev, V = np.linalg.eigh(L)
    blank = 9 * (V * np.sqrt(np.maximum(ev, 0) / (1 - ev / 36))) @ V.T
    T = np.eye(len(L)) - L / 9
    src = np.array(
        [3 * int([tap[0], tap[3]] == marker["partners"]) for tap in p["taps"]]
    )
    transferred = (np.eye(len(L)) - L / 3 + L @ L / 81) @ src
    H = np.diag([3, 1, 1, 1]) / 2
    H[0, 1:] = H[1:, 0] = -0.5
    U = expm(-2j * H)

    # No intermediate read except for the alternative that dephases.
    def matrix(centre):
        out = np.zeros((3, len(C)))
        for k, tap in enumerate(p["taps"]):
            if tap[0] == centre:
                out[tap[1], k] = 1
            if tap[3] == centre:
                out[tap[4], k] = -1
        return out

    A, B = [matrix(i) for i in account["listeners"]]
    for case, row in zip(marker["cases"], account["cases"], strict=True):
        site = row["centre"]
        selector = matrix(site)

        def outward(t):
            return t[1] if t[0] == site else t[4]

        D = selector[[outward(t) for t in case["contacts"]]]
        writes = np.vstack([np.zeros(3), 4 * np.eye(3)])
        paths = writes @ D
        z = paths[:, None, :] - paths[None, :, :]
        visibility = np.exp(-np.einsum("ija,ab,ijb->ij", z, blank, z) / (2 * 54**2))
        for response in [A, B]:
            ret = response @ T @ D.T
            np.testing.assert_allclose(ret[:, 0], -ret[:, 1], atol=1e-16)
            np.testing.assert_allclose(ret[:, 2], 0, atol=1e-16)
        delta = []
        for record in row["trains"]:
            m, n = record["trips"]
            pulse = T @ (3 * (m * C[:, f] + n * C[:, g]))
            for label, M in [("A", A), ("B", B)]:
                np.testing.assert_allclose(
                    M @ pulse, [float(Q(x)) for x in record[label]], atol=1e-14
                )

            def exits(source, sign, dephase):
                E = -1 + D @ (source * transferred + sign * pulse)
                y = U[:, 0] * np.exp(-1j * np.sum((E + writes) ** 2, axis=1) / 108)
                rho = np.outer(y, y.conj()) * visibility
                if dephase:
                    rho = np.diag(rho.diagonal())
                v = (U @ rho @ U.conj().T).diagonal().real
                assert abs(v.sum() - 1) < 1e-14 and 0.001 < v[0] < 0.999
                return v

            def signal(dephase):
                return sum(
                    source * sign * exits((source + 1) // 2, sign, dephase)
                    for source, sign in product((-1, 1), repeat=2)
                )[1:]

            np.testing.assert_allclose(signal(True), 0, atol=1e-14)
            delta.append(signal(False))
        np.testing.assert_allclose(delta[2], 0, atol=1e-14)
        assert abs(delta[3][0] - delta[3][1]) > 1e-9

        def closure(R, S):
            j, k = delta[:2]
            ra, rb = R @ T @ D.T, S @ T @ D.T
            coefficients = [
                ra @ j / (R @ T @ (3 * C[:, f])),
                rb @ j / (S @ T @ (3 * C[:, f])),
                ra @ k / (R @ T @ (3 * C[:, g])),
                rb @ k / (S @ T @ (3 * C[:, g])),
            ]
            return coefficients[0] + coefficients[3] - coefficients[1] - coefficients[2]

        obs = closure(A[1], B[0])
        display = np.exp(2j * np.pi * np.arange(3) / 3)
        angle = closure(display @ A, display @ B)
        assert abs(angle.real) < 1e-14
        for key, x in [("scalar", obs), ("imaginary", angle.imag)]:
            lo, hi = row["closure"]["ordinary"][key]
            assert lo <= x <= hi


def test_relative_path_identity_on_a_displaced_input():
    # Price every path on electric basis vectors with a nonzero spectator
    # shift.  A local shift on X breaks the equality before any averaging.
    H = np.diag([3, 1, 1, 1]) / 2
    H[0, 1:] = H[1:, 0] = -0.5
    U = expm(-2j * H)
    w = np.zeros((4, 5))
    w[1:, :3] = 4 * np.eye(3)

    def exits(E):
        phase = np.exp(-1j * np.sum((E + w) ** 2, axis=1) / 108)
        return U @ (phase * U[:, 0]) / phase[0]

    E = np.array([-1.04, -1.1, -0.86, 3.0, -7.0])
    outside = np.array([0, 0, 0, 5.0, 3.0])
    np.testing.assert_allclose(exits(E + outside), exits(E), atol=1e-14, rtol=0)
    assert (
        np.linalg.norm(exits(E + outside + [1 / 19, -1 / 19, 0, 0, 0]) - exits(E))
        > 0.001
    )
