"""Check the alternative clock phase on either side of a mixing turn."""

from itertools import product

import numpy as np

from . import alternative, carrier


def test_support_from_ports_matches_direct_probability():
    # Keep every shift in the independent evaluation, including the first
    # and last. Move the excited coordinates instead of the ground one.
    axial = (1, -1)
    opposite = (int(carrier.law.ports.OPPOSITE[1]), 1)
    for first, last in product((axial, (5, 1)), (opposite, (0, -1))):
        own = [
            (0, 1, 7, axial),
            (0, 1, 7, first),
            (4, 0, 6, None),
            (4, 1, 6, last),
            (0, 1, 7, opposite),
        ]
        for count in (lambda *args: True, lambda h, r, t: bool(r), lambda h, r, t: h == 0):
            polys = [alternative.polynomial(own, tag, count) for tag in range(3)]
            width = 1
            if first != axial and last != opposite:
                width += sum(count(h, r, t) for h, r, _, t in own[2:4])
            assert all(len(p) == width for p in polys)
            for phase in (0.0, carrier.BETA, -1.32, 2.8):
                z = np.exp(-1j * phase)
                ray = np.array([1.0, 0.0, 0.0], complex)
                for h, ready, price, turn in own:
                    if ready:
                        ray[0] *= carrier.STEP
                    else:
                        ray[1:] *= carrier.wait(price)
                    if count(h, ready, turn):
                        ray[1:] *= z
                    if turn:
                        ray = carrier.mix(*turn) @ ray
                values = np.array(polys) @ (z ** np.arange(width))
                np.testing.assert_allclose(abs(values) ** 2, abs(ray) ** 2, atol=1e-14, rtol=0)
