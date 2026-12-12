"""Independent sign, normalization and sensitivity checks for the two tests."""

import json
from math import cos, pi, sin

import numpy as np
from sympy import I, eye

from model.candidate_laws.reciprocal_seam.openwave.row_02.coherent_reference import (
    measure as m,
)


def test_replay():
    assert m.run() == json.loads((m.HERE / "readings.json").read_bytes())


def test_marginals():
    # The signed command gives one phase per weak constituent at the receiver.
    # Late has one more than early there. At H the difference is reversed.
    rows = json.loads((m.HERE / "readings.json").read_bytes())["fringes"]
    for setting, delta in [
        ("positive", 1),
        ("negative", -1),
        ("idle", 0),
        ("both", 0),
        ("copied", 0),
    ]:
        phase = delta * pi / 6
        for axis, projection in zip("XY", [cos(phase), sin(phase)], strict=True):
            hit, miss = rows[setting][axis]
            assert hit + miss == 0.5
            difference = 0 if setting == "copied" else projection
            assert abs(2 * (hit - miss) - difference) < 3e-12


def test_cross_load_reference():
    # Even retaining both path outputs of a controlled echo cannot read the offset.
    j = m.echo()
    x, y = (eye(104)[:, 7 * a] for a in [5, 6])
    for sign in (-1, 1):
        a, b = (eye(104) + sign * j) * x, (eye(104) + sign * j) * y
        assert not any(u * v for u, v in zip(a, b, strict=True))
        for z in (I, -1, -I):
            assert list(map(abs, a + b)) == list(map(abs, z * a + z**2 * b))
    # Supplying an out-of-menu analyser that mixes the two inputs resolves it.
    assert m.different_loads(j)["external_mixer_plus"] == ["1", "1/2", "0", "1/2"]


def test_cut_response():
    # Every row is a common starting charge. No row contains both negative steps.
    q = np.array([-3, 0, 1])
    shifts = q[None, :] - q[:, None]
    assert set(shifts[0]) == {0, 3, 4} and set(shifts[1]) == {-3, 0, 1}
    assert all(not {-3, -4}.issubset(row) for row in shifts)
    assert m.witness()["archived_colour"][2:] == [4, -4]
