"""Separate propagation and twist checks for the finite diagnostic."""

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil import (
    band as b,
)


def operators():
    diag, edges = b.graph()
    i, j = edges[:, :2].T
    x = edges[:, 2:4] @ b.BASIS / 12
    d = edges[:, 4:] @ b.BASIS / 3

    def make(k, vector):
        H = np.diag(diag).astype(complex)
        J = np.zeros_like(H)
        shift = np.column_stack((x, d)) @ vector
        y = -0.5 * np.exp(1j * k * shift)
        np.add.at(H, (i, j), y)
        np.add.at(H, (j, i), y.conjugate())
        np.add.at(J, (i, j), 1j * shift * y)
        np.add.at(J, (j, i), -1j * shift * y.conjugate())
        return H, J

    return make


def test_actual_translation_cycles():
    for center in (b.c.A, b.c.B):
        bonds = [chain for chain in b.paths() if chain[0][0][0] == center]
        assert len(bonds) == 12
        for outgoing in bonds:
            opposite = outgoing[-1][0][0]
            tip = next(v for v in b.c.around(opposite) if v != center)
            x, y = [v for v in b.c.around(opposite) if v != tip]
            u, v = [v for v in b.c.around(tip) if v != opposite]
            back = b.path(opposite, tip, (x, y), (u, v))
            assert b.translate(back[-1]) == b.translate(outgoing[0])
            dx, dd = b.displacements(outgoing[0], back[-1])
            assert abs(np.linalg.norm(dx @ b.BASIS / 12) - 1) < 1e-13
            assert not np.any(dd)


def test_static_current_cancellation_and_control():
    r = b.solve()
    for name in ("charge", "centroid"):
        np.testing.assert_allclose(
            r["response"][name]["static"], r[name]["relaxed"][0][0], atol=2e-12, rtol=0
        )
    assert r["changed_phase"] > 1e-8
    assert r["charge"]["fixed"][0][0] > 2
    assert np.max(np.abs(r["charge"]["relaxed"])) < 1e-22
    m = r["centroid"]["relaxed"][0][0]
    assert m > 1e-7
    np.testing.assert_allclose(r["centroid"]["relaxed"], m * np.eye(2), atol=1e-16)


def test_measured_band_velocity_and_uniform_gauge_twist():
    make = operators()
    response = b.solve()["centroid"]["relaxed"][0][0]
    for k in (-0.01, 0.01):
        bare = np.linalg.eigvalsh(make(k, [1, 0, 0, 0])[0])
        for vec in ([1, 0, 0, 0], [1, 0, 13, -17]):
            H, J = make(k, vec)
            levels, states = np.linalg.eigh(H)
            np.testing.assert_allclose(levels, bare, atol=1e-12, rtol=0)
            psi = states[:, 0]
            # Keep the centroid meter fixed under the large electric twist.
            # Differentiate the centroid phase alone in the twisted generator.
            Jx = make(0, [1, 0, 0, 0])[1]
            moving = abs(Jx) > 0
            Jx[moving] *= H[moving] / make(0, vec)[0][moving]
            assert abs(np.vdot(psi, Jx @ psi).real / k - response) < 2e-12


def test_impulse_against_evolved_current():
    make = operators()
    for vec in ([1, 0, 0, 0], [0, 0, 1, 0]):
        H, J = make(0, vec)
        levels, states = np.linalg.eigh(H)
        psi = states[:, 0]
        amp = states[:, 1:].conj().T @ J @ psi
        delta = levels[1:] - levels[0]
        fixed = b.solve()["charge" if vec[2] else "centroid"]["fixed"][0][0]
        for t in (0, 0.37, 1.5):
            predicted = fixed - 2 * np.sum(
                abs(amp) ** 2 * (1 - np.cos(delta * t)) / delta
            )

            def average(k):
                Hk, Jk = make(k, vec)
                vals, ev = np.linalg.eigh(Hk)
                packet = ev @ (np.exp(-1j * t * vals) * (ev.conj().T @ psi))
                return np.vdot(packet, Jk @ packet).real

            step = 1e-5
            assert abs((average(step) - average(-step)) / (2 * step) - predicted) < 1e-8
