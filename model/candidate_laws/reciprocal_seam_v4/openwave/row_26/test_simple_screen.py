"""Check the blank by complete reduction and the slopes by finite contrasts."""

from fractions import Fraction as Q
from itertools import combinations
import json

import numpy as np

from . import simple_screen as s


def test_full_reductions_and_expiry():
    assert tuple(sum(s.LAYERS[:6], ())) == s.n.VISITS
    words = s.n.basis()[1]
    slots = words @ (3 ** np.arange(8, -1, -1))
    a, b = s.launch()
    psi = (a + 1j * b).T
    for step, layer in enumerate(s.LAYERS):
        for e in layer:
            psi = psi + 1j * psi[:, s.perm(e)]
        amp = np.zeros(3**9, dtype=complex)
        amp[slots] = psi[0]
        for region in s.REGIONS:
            k = [s.n.LABELS.index(i) for i in region]
            z = np.moveaxis(amp.reshape((3,) * 9), k, (0, 1, 2)).reshape(27, -1)
            gram = z @ z.conj().T
            flat = np.array_equal(27 * gram, np.eye(27) * np.trace(gram))
            assert flat == (step < 6 or region == "BFA")
        # Directly count the seven common-colour outcomes on the GHI register.
        if step == 5:
            yes = (words[:, 6] == words[:, 7]) & (words[:, 7] == words[:, 8])
            counts = abs(psi[:, yes]) ** 2
            prob = counts.sum(axis=1) / (abs(psi) ** 2).sum(axis=1)
            np.testing.assert_allclose(
                prob, [1 / 9, 1 / 36, 5 / 36, 1 / 9, 1 / 9, 1 / 81, 13 / 81], atol=1e-14
            )


def test_finite_dials():
    assert json.loads(s.OUT.read_bytes()) == json.loads(json.dumps(s.report()))
    for step, (pairs, regions) in enumerate(s.history()):
        if step == 6:
            assert pairs["GH"][0] == Q(5, 24)
            continue
        if step <= 2:
            assert all(s.contrast(v)[1] == 0 for v in pairs.values())
        for name, target in zip(s.REGIONS, (-20, 0, 5), strict=True):
            for edge in combinations(name, 2):
                row = pairs["".join(sorted(edge))]
                assert row[0] == Q(1, 3)
                assert s.contrast(row)[1] == 0
            col = regions[name]
            assert s.contrast(col["cycle"])[1] == (Q(target, 27) if step else 0)
            assert s.contrast(col["all_same"])[1] == (Q(target, 270) if step else 0)
        if step:
            assert s.contrast(regions["GHI"]["cycle"])[0] == Q(-4, 9)
            assert s.contrast(regions["GHI"]["swap_sum"])[0] == Q(-4, 3)
