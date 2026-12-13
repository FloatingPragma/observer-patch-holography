from fractions import Fraction as Q
from itertools import product
from cmath import exp
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.interval import (
    read as r,
)


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_parity():
    # Enumerate local settings. Each parity flips every bit. The two signed
    # sums must remove every coherence except the specified one.
    for m in [3, 4]:
        allbits = list(product((0, 1), repeat=m))
        for bits in allbits:
            z = 0j
            for settings in allbits:
                a = sum(settings)
                flip = np.prod(
                    [
                        1j * (-1) ** b if j else 1
                        for j, b in zip(settings, bits, strict=True)
                    ]
                )
                z += flip * (1j**a)
            assert z == (2**m if all(bits) else 0)
        for n in (1, 5, 9, 16):
            # Independent comparison of full parity with the bank decoder.
            for origin in (0.2, -0.17):
                signal = exp(1j * (origin - m * n / 108))
                p, _ = r.stamp(m, n, origin)
                assert abs(complex(*(x - 0.5 for x in p)) * 2**m - signal) < 2e-8


def test_running():
    _, p, C, _, cuts = r.charts(False)
    # Exact staggered paths with an arbitrary transverse initial displacement,
    # unequal arrival amplitudes and an unread spectator hand sector.
    for index, (taps, d) in enumerate(cuts):
        other, v = cuts[1 - index]
        start = list(map(Q, 13 * C[:, 0] - 9 * C[:, 1] + 4 * C[:, 8]))
        for j in other[::2]:
            start[j] += v[j]
        y = [start, [a + b for a, b in zip(start, d, strict=True)]]
        b = [[Q()] * C.cols for _ in y]
        for n in range(16):
            if n in (4, 8, 15):
                for k in (0, 1):
                    y[k] = [
                        x + int(z)
                        for x, z in zip(y[k], C[:, 3 if n == 8 else 0], strict=True)
                    ]
            assert sum(t * t - x * x for t, x in zip(y[1], y[0], strict=True)) == len(
                taps
            )
            for k in (0, 1):
                y[k], b[k] = r.pump.step(p, y[k], b[k])
            assert b[0] == b[1]
            assert [a - bb for a, bb in zip(y[1], y[0], strict=True)] == d
