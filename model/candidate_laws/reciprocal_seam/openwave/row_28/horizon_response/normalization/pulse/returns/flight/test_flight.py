"""Independent stepping, onset decoding, local disturbance and missed appointments."""

import json
from functools import cache
from fractions import Fraction as Q
import numpy as np
import sympy as sy

from . import read as r


@cache
def inputs():
    _, _, c = r.G.setup()
    d = r.kernel(r.first.frequency(sy.Matrix((c.T @ c).tolist()), 0))
    w = [x - y for x, y in zip(d + [0], [0] + d, strict=True)]
    return c.astype(object), w, json.loads((r.HERE / "record.json").read_bytes())


def test_receipt():
    data = r.record()
    assert inputs()[-1] == data
    near, far = data["reports"]
    assert [v["known_zero_count"] for v in (near, far)] == [49, 49]
    assert [v["modulus"] for v in (near, far)] == [2, 7]
    assert [v["shot"]["first"] for v in (near, far)] == [2, 3]
    assert [v["shot"]["source_known_at"] for v in (near, far)] == [6, 5]
    assert [v["shot"]["bits_to_four"] for v in (near, far)] == [8, 8]
    assert [v["shot"]["worst_bits"] for v in (near, far)] == [11, 11]


def test_forward_unannounced():
    c, w, data = inputs()
    # Free motion from arbitrary nonzero initial readings, then one unannounced sharp transfer.
    shots = json.loads(r.R.MODES.read_bytes())["sharp"]["strict_seams"]
    for s in shots:
        e = np.arange(len(c), dtype=object) - 60
        b = np.arange(len(c.T), dtype=object) - 13
        den = 1
        samples = []
        at = 55 + r.SOURCES.index(s["edge"])
        for i in range(at + 65):
            if i == at:
                e[s["edge"]] += s["nonzero"] * den
            samples.append([Q(e[a["edge"]], den) for a in data["reports"]])
            b = 9 * b - c.T @ e
            e = 9 * e + c @ b
            den *= 9
        for a, h in zip(data["reports"], zip(*samples), strict=True):
            word = a["codes"][r.SOURCES.index(s["edge"])]
            for t in range(51, len(samples)):
                obs = sum(
                    z * x for z, x in zip(w, h[t - 51 : t + 1][::-1], strict=True)
                )
                assert obs.denominator == 1
                assert obs % 2 == (int(word[t - at]) if at <= t < at + 52 else 0)
            assert w[-1] * h[0] != 0


def test_drive():
    c, w, data = inputs()
    # One parity branch relative to its unshifted partner in units of pi.
    for a in data["reports"]:
        j, n = a["edge"], a["shot"]["first"]
        e = np.zeros(len(c), dtype=object)
        b = np.zeros(len(c.T), dtype=object)
        den = 1
        for t, g in enumerate(reversed(w)):
            if t == len(w) - 1 - n:
                assert Q(e[71], den) == a["source_shift_over_pi"] != 0
            b = b + 18 * g * den * c[j]
            b = 9 * b - 3 * c.T @ e
            e = 9 * e + c @ b // 3
            den *= 9
        assert not any(b) and not any(e)


def test_overlap_phase():
    # An unfinished second meter can rotate the first one.
    c, w, data = inputs()
    g = sy.Matrix((c.T @ c).tolist())
    for a, face in zip(data["reports"], [6, 0], strict=True):
        assert c[a["edge"], face] ** 2 == 1
        H = r.first.brackets(g, face, 51)
        u = sy.Matrix(w[::-1])
        v = sy.Matrix([0] + w[:0:-1])
        assert (H * u).is_zero_matrix
        A = sum(
            (u[i] * v[k] + u[k] * v[i]) * H[i, k] for i in range(52) for k in range(i)
        )
        assert A != 0
        assert A == 2 * sum(u[i] * v[k] * H[i, k] for i in range(52) for k in range(i))
