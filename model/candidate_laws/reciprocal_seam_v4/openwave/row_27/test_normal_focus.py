"""Replay all twenty input amplitudes on both enrolled, reflected trees.

L221 is the unique short front, with two moves and a stay. L234456
has five moves and one wait off contact. Each route transports the
remaining neutral amplitudes isometrically, giving scalar front effects.
At later stops retain interference between earlier yes and no branches.
"""

from math import hypot, pi, sin

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ..row_26 import probe_guide as guide
from . import normal_focus as nf


@pytest.mark.parametrize("reverse", [False, True])
def test_whole_launch_space(reverse):
    sides = (5, 2) if reverse else (2, 5)
    s, layers, u, pos = guide.open_guide(
        guide.registration()["1235"], sides, (1, 0), field=0
    )
    assert list(map(set, layers)) == [
        {(2, 0), (5, 0)},
        {(2, 3), (4, 5)},
        {(1, 2), (3, 4), (5, 6)},
    ]
    sender = 1370901769 if reverse else 1370901771
    assert s.exterior[s.owners.index(sender)] == sum(map(abs, s.exterior)) == 1
    steps = [csr_matrix(-1j * s._generator(layer)) for layer in s.layers]
    eye = np.eye(20)
    ix = [guide.WORDS.index(w[::-1] if reverse else w) for w in guide.WORDS]
    gap = hypot(pi / 2, 1 / 108)
    p = (pi / 2 * sin(gap / 2) / gap) ** 2
    stops = [("1", 3, p**2 * (1 - p)), ("6", 6, p**5)]
    for t in range(10):
        if t:
            u = expm_multiply(steps[(t - 1) % 3], u)
        x = u[:, :20]
        np.testing.assert_allclose(x.conj().T @ x, eye, rtol=0, atol=1e-13)
        for target, front, rate in stops:
            if t > front and t != front + 3:
                continue
            site = 6 - int(target) if reverse else int(target) - 1
            here = pos[:, site] == 1
            a = x[here]
            actual = a.conj().T @ a
            predicted = nf.hit(target, t)[np.ix_(ix, ix)]
            np.testing.assert_allclose(actual, predicted, rtol=0, atol=1e-13)
            if t <= front:
                np.testing.assert_allclose(
                    actual, (rate if t == front else 0) * eye, rtol=0, atol=1e-13
                )
            else:
                # The extra columns are the earlier yes branch alone.
                yes = u[here, 20:]
                no = a - yes
                monitored = yes.conj().T @ yes + no.conj().T @ no
                assert np.trace(actual - monitored).real / 20 > 0.05
        if t in (3, 6):
            slot = int(reverse) if t == 3 else int(not reverse)
            mask = pos[:, 5 * slot] == 1
            u = np.column_stack((x, x * mask[:, None]))
