from fractions import Fraction as F
from itertools import product
import json

import numpy as np

from . import two_volumes as t
from .history_check import compare
from ..row_27 import port_pulse as port

data = json.loads(t.OUT.read_bytes())


def test_fitted_direction_and_independent_meters():
    compare(t.read(), data, ("J", "Y"))
    hidden, _ = t.hidden()
    states, (a, b) = t.b.sr.inputs()
    whole = t.b.sr.whole_meter(states["reference"])
    for name, d in (("J", hidden), ("Y", 2 * t.ns.direction() / t.ns.DEN)):
        expected = np.array(data[name]) / t.SCALE
        assert np.linalg.norm(b @ a @ d @ a.conj().T @ b.conj().T - d) < 1e-12
        assert abs(np.vdot(d, whole).real - expected[0]) < 1e-10
        for z in (d, a @ d @ a.conj().T):
            for i in (0, 1):
                assert np.linalg.norm(t.b.sr.o.region(z, i, 4)) < 1e-12
            r = t.b.h.h.signals(z, (a, b) if z is d else (b, a))
            assert max(abs(r[:4])) < 1e-11 and abs(r[4] - expected[1]) < 1e-10
        # Independent complex port, both signs propagated separately.
        signed = 0
        p = port.rays()[0]
        for sign in (-1, 1):
            gate = np.kron(port.exposure(sign * port.ANG), np.eye(81))
            u = np.linalg.matrix_power(b @ a, 9) @ gate
            last = (u @ d @ u.conj().T).reshape(81, 3, 81, 3).trace(axis1=0, axis2=2)
            signed += sign * np.vdot(p, last @ p).real
        assert abs(signed - expected[2]) < 1e-10


def test_hiding_one_more_record_leaves_whole_response_and_both_allow_it():
    scale = data["scale"]
    for sides in product((-1, 1), repeat=6):

        def sample(key, signs):
            return [
                F(r + e * s, scale)
                for r, e, s in zip(data[key], data["error"], signs, strict=True)
            ]

        a, b, c = sample("J", sides[:3])
        x, y, z = sample("Y", sides[3:])
        assert a - b / y * x > F(".00150")
        assert a - c / z * x < -F(".00069")
        # With both records allowed the two missing coordinates can be recovered.
        i = (a * z - x * c) / (b * z - y * c)
        j = (b * x - y * a) / (b * z - y * c)
        assert i < 0 < j and a == i * b + j * c and x == i * y + j * z
