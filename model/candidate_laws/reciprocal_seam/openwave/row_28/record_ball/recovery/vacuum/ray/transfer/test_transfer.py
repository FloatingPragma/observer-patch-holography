from fractions import Fraction as Q
import json
from math import sin

import numpy as np

from . import read


def test_replay():
    assert json.loads(json.dumps(read.audit())) == json.loads(
        (read.HERE / "record.json").read_bytes()
    )


def test_calibration_by_matrix_units():
    # Trace the actual preparation over b and j after an arbitrary effect on j.
    a, b, r = range(3)
    psi = read.ref.prepare()
    for i, j in np.ndindex(3, 3):
        projected = np.einsum("xk,yk->xy", psi[:, :, i], psi[:, :, j].conj())
        assert abs(projected[b, b] - projected[r, r]) < 1e-14
        assert abs(projected[b, a]) < 1e-14
        expected = np.diag([i == j == r, i == j == a, i == j == a]) / 3
        np.testing.assert_allclose(
            projected.diagonal(), expected.diagonal(), atol=1e-14
        )


def test_incidence_and_confounds():
    for x, y in np.ndindex(2, 2):
        near, far = -Q(x, 27), Q(x - 34 * y, 243)
        for f in [near, far]:
            for sign in [-1, 1]:
                prob = read.blocks(sign * f)[1].trace().real
                assert abs(prob - sin(float(f) / 27) ** 2 / 3) < 1e-16
        assert (read.blocks(near)[1].trace().real > 1e-12) == bool(x)
        assert (read.blocks(far)[1].trace().real > 1e-12) == bool(x or y)


def test_independent_clock():
    for c in json.loads((read.HERE / "record.json").read_bytes())["stations"]:
        np.testing.assert_allclose(
            c["clock"]["rates"],
            [(3 * sin(2 * n / 27) ** 2 + sin(n / 24) ** 2) / 5 for n in range(4)],
            rtol=0,
            atol=1e-15,
        )
