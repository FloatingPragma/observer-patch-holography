"""Independent controls for the thickness and the count resolution."""

from fractions import Fraction as F
import json
from math import ceil, floor

from . import read


def test_replay():
    assert read.record() == json.loads((read.HERE / "record.json").read_bytes())


def test_minimum():
    r = read.record()
    hypotheses = r["hypotheses"]
    assert hypotheses[0]["grain"][0] > hypotheses[1]["grain"][1]
    n = r["clock"]["trips"]
    for k in range(1, n + 1):
        options = []
        for h in hypotheses:
            lo, hi = [F(k * v, r["scale"]) for v in h["round_trip"]]
            assert floor(lo) == floor(hi) and ceil(lo) == ceil(hi)
            options.append({floor(lo), ceil(hi)})
        assert bool(options[0] & options[1]) == (k < n)


def test_scale_control():
    # Synthetic layer with exact rational constants. A change of only
    # the squared charge modifies both the phase and the magnetic shear.
    def local(g2, L):
        T = F(1)
        u = T * g2 / L
        volume_area = F(7, 4)
        electric = F(5, 3) * u
        magnetic = T**2 / (u * volume_area)
        return electric, magnetic, 2 * L / T

    g2, L = F(1, 90), F(2, 5)
    e, m, t = local(g2, L)
    e1, m1, t1 = local(2 * g2, 2 * L)
    assert (e1, m1, t1) == (e, m, 2 * t)
    assert local(2 * g2, L) == (2 * e, m / 2, t)
