"""Check independent field response, phase ambiguity and complete-source comparison."""

from math import hypot, pi

import numpy as np
from scipy.linalg import expm
from pathlib import Path
import json

from ...runner import check
from ..joint_field import vacuum
from . import scale


def test_saved():
    check(
        scale.read(), json.loads(Path(scale.__file__).with_suffix(".json").read_bytes())
    )


def test_field_response():
    data = scale.field()
    c, ix, _, _, _, _, lift, rotation, _ = vacuum.modes()
    assert c.seams[ix[2]] == scale.R
    # The same impulse found from the first two electric quadratures.
    f = lift[ix[2]]
    y = 2 * scale.ETA * np.vdot(f, rotation * f).imag
    assert abs(y - data["signed_half_difference"]) < 1e-13
    assert np.linalg.norm(lift[c.index[0, 16]]) < 1e-13
    # A common mixed occupation can hide a rescaled bracket from every
    # symmetrized Gaussian noise measurement, even at multiple times.
    s = scale.meter(data)["alias_factor"]
    n = (s - 1) / 2
    x = lift[ix] * rotation**5
    g = (lift[ix] @ x.conj().T).real
    altered = (2 * n + 1) * (lift[ix] / np.sqrt(s) @ (x / np.sqrt(s)).conj().T).real
    np.testing.assert_allclose(g, altered, atol=1e-13, rtol=0)


def test_integer_counts():
    chi, g = 1 / 108, pi / 4
    s = 1 + pi / hypot(g, chi / 2)
    h = chi * np.diag([0, 1]) + g * np.array([[1, -1], [-1, 1]])
    for t in (1, 2, 3, 17):
        a = expm(-1j * t * h)
        b = expm(-1j * t * s * h)
        z = b @ a.conj().T
        np.testing.assert_allclose(z, z[0, 0] * np.eye(2), rtol=0, atol=1e-12)
    assert abs(1 - 1 / s) > 0.79


def test_echo_and_charge_zero():
    layer = [6, 2]
    z = complex(*scale.echo(1 / 108, pi / 4, layer))
    assert abs(z - complex(*scale.echo(5 / 108, 5 * pi / 4, layer))) > 0.5
    assert abs(complex(*scale.echo(0, pi / 4, layer)) - 1) < 1e-12
    for p in (0, 1):
        a = scale.arm(p, 1 / 108, pi / 4, layer)
        assert all((w.count(4), w.count(5), w.count(1)) == (2, 2, 6) for w in a)
        assert all(w[-1] == 4 + p for w in a)
