from fractions import Fraction
import json

import numpy as np
import pytest
from scipy.stats import ncx2

from ..chime import sphere
from ..unison_dwell.read import receive
from . import gravity_direct as gd
from . import tick


def test_exterior_elimination():
    r0, r = Fraction(3, 4), Fraction(7, 8)
    assert (1-r**2)/(1-r0**2) == Fraction(15, 28)
    slope = 2*(r*r/r0**3-1/r)
    assert slope == Fraction(254, 189)
    assert gd.lever(float(r)) == pytest.approx(float(slope))
    assert gd.lever(gd.RIM) == 0
    for m in (Fraction(0), Fraction(1, 8)):
        k = 1-2*m/r0**3
        assert 1-2*m/r0-k*r0*r0 == 1-r0*r0
        assert 1-2*m/r-k*r*r == 1-r*r+m*slope


def test_no_detector_in_selection_or_forecast():
    info, tape, _, _ = receive(gd.HERE/"records"/"L1-7092")
    data = gd.exterior(info, tape)
    blank = gd.exterior(info, dict(lo=tape["lo"], hi=tape["hi"],
                                   rate=np.zeros_like(tape["rate"])))
    for name, stats in data.items():
        np.testing.assert_array_equal(stats[:3], blank[name][:3])
        assert stats[3] > blank[name][3] == 0


def test_calibrated_control_and_tail():
    # Deterministic mean readout, not an additional simulated history.
    n, r = 8000, 7/8
    base, weight = n*(1-r*r), n*gd.lever(r)
    for m in (0., gd.CONTROL):
        lam = 4*(base+m*weight)/3
        out = gd.sensitivity([n, base, weight, 2*n+lam])
        assert out["m_estimate"] == pytest.approx(m, abs=1e-12)
        assert out["m_se_at_zero"] == pytest.approx(np.sqrt(n*(2.25+3*(1-r*r)))/weight)
        upper = out["upper95"]
        target = 4*(base+upper*weight)/3
        assert ncx2.cdf(2*n+lam, 2*n, target) == pytest.approx(.05)
        assert upper > m
        assert (upper < gd.CONTROL) == (m == 0.)
    assert gd.sensitivity([n, base, weight, 1])["upper95"] is None


def test_predictable_counts_from_opposite_endpoint():
    info, tape, _, _ = receive(gd.HERE/"records"/"L2-7093")
    expected = gd.contacts(info, tape)
    # All final-write comparisons precede the final clock reading.
    tape["rate"][-1] = 1e3
    np.testing.assert_array_equal(gd.contacts(info, tape), expected)
    # Decode each higher-numbered endpoint's own appointment copy.
    n, t = len(info["faces"]), info["passes"]
    degree = np.bincount(np.ravel(info["faces"]))
    before = []
    for face in info["faces"]:
        c = min(v for v in face if degree[v] == 6)
        q = tick.measure(tape["rate"][:-1, c, 2:])
        before.append(np.r_[0, tick.counter(np.cumsum(q))])
    counts = np.zeros((2, 4), int)
    words = sphere._codes(info).reshape(n, t, 3).astype(int)
    for i, partners in enumerate(info["partners"]):
        for k, j in enumerate(partners):
            if i < j:
                continue
            for u, word in enumerate(words[i, :, k]):
                a, b, x = word//27, word//9 % 3, word//3 % 3
                if (a == 1) == (b == 1):
                    continue
                end, other = (i, j) if x != 1 else (j, i)
                ticks, alt = before[end][u], before[other][u]
                counts[(a+b)//2] += [1, a != x, ticks != alt, ticks < alt]
    np.testing.assert_array_equal(counts, expected)


def test_replay_all():
    saved = json.loads((gd.HERE/"gravity_direct.json").read_text())
    fresh = gd.run()
    assert sum(d["writes"] for d in fresh["individual"].values()) == 420
    for label in ("L1", "L2", "shorter"):
        for key in ("opening", "window", "vacancy", "double", "both"):
            for field, value in fresh[label][key].items():
                assert value == pytest.approx(saved[label][key][field], rel=1e-8, abs=1e-12)
    assert fresh["L2"]["opening"]["upper95"] > gd.CONTROL
    assert fresh["L2"]["window"]["upper95"] < gd.CONTROL
    low, high = fresh["L2"]["both"]["interval95"]
    assert .45 < low < .5 < high < .55
