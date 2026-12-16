"""Direct charge reading using the registered flux-sector matrices."""

from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import five_sites as native
from . import tap_coefficient as exact


def test_receipt_and_control():
    report = json.loads(Path(exact.__file__).with_suffix(".json").read_bytes())
    assert report == exact.coefficient()
    assert report["k"][1] < report["zero_detuning_k"][0]
    target = np.array(report["times_k"])
    for scale, key in ((1, "k"), (0, "zero_detuning_k"), (-1, "k")):
        d = np.zeros((5, 5))
        unread = np.zeros((5, 5))
        swaps = np.zeros((5, 4))
        for a, b, c, e in product((1, 2), repeat=4):
            sign = prod(3 - 2 * i for i in (a, b, c, e))
            s = native.sector((a, b, 5, c, e))
            j = native.location(s)
            np.testing.assert_allclose(
                s.electric, abs(j - 2) * 16 / 108, atol=1e-14, rtol=0
            )
            # Change only the detuning coefficient. The sign method below
            # reads the location rates directly, with no colour tomography.
            s.electric *= scale
            v = s.launch()
            dephased = v[:, None]
            steps = [expm(-1j * s._generator(layer)) for layer in s.layers]
            for t in range(5):
                if t:
                    v = steps[(t - 1) % 2] @ v
                    dephased = steps[(t - 1) % 2] @ dephased
                    if t == 1:
                        dephased = v[:, None] * (j[:, None] == np.arange(5))
                d[t] += sign * np.bincount(j, abs(v) ** 2, minlength=5) / 16
                for i, edge in enumerate(native.EDGES):
                    perm = s.swaps[s.edges.index(edge)]
                    swaps[t, i] += sign * np.vdot(v, v[perm]).real / 16
                unread[t] += (
                    sign * np.bincount(j, (abs(dephased) ** 2).sum(1), minlength=5) / 16
                )
        k = sum(report[key]) / 2e18
        np.testing.assert_allclose(d[:4], 0, atol=1e-14, rtol=0)
        np.testing.assert_allclose(d[4], k * target, atol=1e-14, rtol=0)
        np.testing.assert_allclose(unread, 0, atol=1e-14, rtol=0)
        s12 = (
            k
            if not scale
            else sum(report["sign12" if scale == 1 else "reversed_sign12"]["total"])
            / 2e18
        )
        np.testing.assert_allclose(swaps[:3], 0, atol=1e-14, rtol=0)
        np.testing.assert_allclose(swaps[3], [0, s12, 0, 0], atol=1e-14, rtol=0)
        # The last B matching conserves the sum of electric and exchange prices.
        np.testing.assert_allclose(
            swaps[4, 1::2].sum(),
            s12 - scale * 16 / 108 * k / (np.pi / 4),
            atol=1e-14,
            rtol=0,
        )
