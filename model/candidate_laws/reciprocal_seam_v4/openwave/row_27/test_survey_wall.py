"""Two stationary sources with equal live pair records and opposite restored responses."""

from itertools import product

import numpy as np

from ..row_26 import mechanical_wall as wall
from . import dispersion_survey as d


def pair_rotations():
    """216 shared qutrit rotations. The pair average is checked on all matrix units."""
    x, y = np.indices((3, 3))
    w = np.exp(2j * np.pi / 3)
    for a, b in product(range(3), (1, 2)):
        base = [(x == (b * y) % 3) * w ** ((a * x**2) % 3)]
        base += [
            w ** ((a * x**2 + b * x * y + c * y**2) % 3) / np.sqrt(3) for c in range(3)
        ]
        for matrix, k, shift in product(base, range(3), range(3)):
            u = np.roll(matrix * w ** ((k * x) % 3), shift, axis=0)
            yield np.kron(u, u)


def test_shared_colour_average():
    rotations = np.stack(list(pair_rotations()))
    assert rotations.shape == (216, 9, 9)
    eye = np.eye(9)
    assert np.max(abs(rotations @ rotations.conj().transpose(0, 2, 1) - eye)) < 2e-15
    swap = eye[np.arange(9).reshape(3, 3).T.ravel()]
    odd = (eye - swap) / 2
    even = eye - odd
    empirical = np.einsum("nai,nbj->abij", rotations, rotations.conj()) / len(rotations)
    predicted = sum(np.einsum("ab,ij->abij", p, p) / p.trace() for p in [odd, even])
    np.testing.assert_allclose(empirical, predicted, atol=2e-15, rtol=0)


def pair(z, i, j, rotations):
    # Every registered turn commutes with applying the same colour rotation
    # everywhere. Rotate only the retained pair after tracing out the other four.
    x = z.reshape((3,) * 6 + (-1,))
    v = np.moveaxis(x, [i, j], [0, 1]).reshape(9, -1)
    return (rotations @ (v @ v.conj().T) @ rotations.conj().transpose(0, 2, 1)).mean(0)


def test_survey_wall():
    s = d.s
    cases = dict(wall.launches())
    rotations = np.stack(list(pair_rotations()))
    sources = [cases[k] for k in ("even_inner", "diluted_three")]
    blank = cases["dephased"]
    # I/729 + T twirl(source - blank) ± H (beam - blank).
    # Both sources are positive on the full space. Diluted three occupies
    # the zero- and three-marker sectors, outside the probe's support.
    for z in [*sources, blank]:
        assert abs(np.vdot(z, z) - 1) < 1e-14
    assert not (sources[1].conj().T @ blank).any()
    np.testing.assert_allclose(blank.conj().T @ blank, s.EYE / 6, atol=1e-15)
    # Twirling preserves the upper bound I/6 on the blank. The marker
    # probe has eigenvalues 5/6, -1/6 and zero on the remaining sectors.
    assert 1 / 729 - d.T / 6 - d.H * 5 / 6 > 4.42e-5

    def detector_hit(rho, ray):
        v = np.zeros(9, complex)
        v[[3, 1]] = ray
        return np.vdot(v, rho @ v).real

    fringe = [pair(wall.turn(z, wall.A), 0, 2, rotations) for z in sources]
    np.testing.assert_allclose(*fringe, rtol=0, atol=2e-15)
    for held in (False, True):
        order = wall.A + (wall.HELD if held else wall.B) + wall.A
        back = [pair(wall.turn(z, order), 2, 3, rotations) for z in [*sources, blank]]
        offset = d.T * np.array(
            [[detector_hit(r - back[2], ray) for ray in d.RAYS] for r in back[:2]]
        )
        expected = np.array([-1, 2, -1]) / 24576 if held else np.zeros(3)
        b = s.T[0].conj().T @ s.B if held else s.B
        for k in d.PITCH:
            # Keep the signed probe fixed while changing the twirled source.
            raw = d.readings((s.A, b @ s.A, s.A @ b @ s.A), 0 * s.EYE, k)
            hits = np.array(raw["back"]) + offset[:, :, None]
            for sign in range(2):
                np.testing.assert_allclose(
                    hits[0, :, sign] - hits[1, :, sign], expected, rtol=0, atol=1e-15
                )
            bands = [d.invert(dict(raw, back=h))[1] for h in hits]
            assert abs(bands[0] - bands[1]) < 1e-10
            # The pitch pi/2 separates the two schedules in the signed
            # probe itself, although it cannot distinguish the two sources.
            if k == np.pi / 2:
                target = 3 / 16 if held else 1 / 4
                assert abs(np.cos(bands[0]) ** 2 - target) < 1e-10
