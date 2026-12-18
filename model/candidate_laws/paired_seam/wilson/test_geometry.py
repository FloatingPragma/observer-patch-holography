"""Spin frame checks at the overlap of the two charts."""

import numpy as np

from . import geometry
from .geometry import build_wilson_dirac, load_sphere, su2_stereographic_frame


def test_spin_lift_and_tangent_frame_near_the_chart_boundary():
    # Rotate a latitude just inside the chart through all azimuths. This
    # exercises the poorly conditioned sites independently of the eigensolver.
    _, _, _, basis = su2_stereographic_frame(np.eye(3))
    angle = np.arange(128) * (2 * np.pi / 128)
    z = -1 + 1.1e-6
    radius = np.sqrt((1 - z) * (1 + z))
    points = np.column_stack((radius * np.cos(angle), radius * np.sin(angle),
                              np.full_like(angle, z))) @ basis
    spin, u, v, _ = su2_stereographic_frame(points)
    assert np.max(abs(spin.conj().transpose(0, 2, 1) @ spin - np.eye(2))) < 1e-12
    assert np.max(abs(np.cross(u, v) - points)) < 1e-12


def test_south_chart_lift_matches_both_axes_and_normal():
    _, _, _, basis = su2_stereographic_frame(np.eye(3))
    angle = np.arange(64) * (2*np.pi / 64)
    z = -1 + np.resize([0., 1e-14, 7e-7, 1.1e-6], angle.shape)
    r = np.sqrt((1-z)*(1+z))
    points = np.column_stack([r*np.cos(angle), r*np.sin(angle), z]) @ basis
    s, u, v, _ = su2_stereographic_frame(points)
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    for axis, vector in zip(pauli, (u, v, points), strict=True):
        expected = np.einsum("ni,ijk->njk", vector @ basis.T, pauli)
        actual = s @ axis @ s.conj().transpose(0, 2, 1)
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)


def test_dirac_transport_across_south_chart(monkeypatch):
    original = load_sphere(1)
    embed = geometry.embed_sphere
    source = np.stack([original[key][0] for key in ("e1", "e2", "C")])
    rotation = source.T @ np.diag([1., -1., -1.]) @ original["B"]

    def rotated(nb, back):
        x, c, *rest = embed(nb, back)
        return x @ rotation, c @ rotation, *rest

    monkeypatch.setattr(geometry, "embed_sphere", rotated)
    changed = load_sphere(1)
    assert changed["C"][0] @ changed["B"][2] < -1 + 1e-12

    def observations(g):
        phases = dict(zip(zip(g["ei"], g["ej"]), g["omega_ij"]))
        phases.update({(b, a): w.conj() for (a, b), w in list(phases.items())})
        loops = [np.prod([phases[i, j] for i, j in zip(row, row[1:]+row[:1])])
                 for row in g["corner_loops"]]
        return np.r_[loops, np.linalg.eigvalsh(build_wilson_dirac(g).toarray())]

    np.testing.assert_allclose(observations(changed), observations(original), rtol=0, atol=1e-11)
