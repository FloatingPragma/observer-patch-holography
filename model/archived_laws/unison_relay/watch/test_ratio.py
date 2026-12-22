"""Delivered comparisons, analytic calibration controls and unresolved aliases."""

from cmath import exp
import json
from math import cos, floor, pi, sqrt

from flint import arb, ctx
import pytest

from . import ratio, runs


def test_delivered_rates():
    measured = ratio.report()
    assert measured == json.loads((runs.HERE / "ratio.json").read_bytes())
    for row in measured["charge"].values():
        for key in ("rate_opposed", "rate_free_start"):
            lo, hi = row[key]
            assert 0.99 < lo < 1 < hi < 1.01
        ((lo, hi),) = row["rate_fixed_start"]
        assert 0.9992 < lo < 1 < hi < 1.0006
        for t, results in row["dwell"].items():
            c = cos(int(t)*pi/6)
            for key in ("cosine_0_pi", "cosine_quarter_three_quarters"):
                lo, hi = results[key]
                assert lo < c < hi
            lo, hi = results["norm_residual"]
            assert lo < 0 < hi
    for t, changes in measured["fixed_start_phase_change_rad"].items():
        for label, q in (("plus", 1), ("minus", -1)):
            lo, hi = changes[label]
            assert lo < -5*q*(int(t)-1)/18 < hi
            assert not lo <= 0 <= hi
        lo, hi = changes["sum"]
        assert lo < 0 < hi
    lo, hi = measured["even_rate_change"]["free_start"]
    assert -0.009512 < lo < 0 < hi < 0.010987
    lo, hi = measured["even_rate_change"]["fixed_start"]
    assert -0.000778 < lo < 0 < hi < 0.001212


def calibration(offset=0.0):
    """Analytic probes only. Deliberately use a different rate and arbitrary phases."""
    a, rho = (5-sqrt(5))/10, (3+sqrt(5))/2
    probes = {}
    for q in ratio.CHARGES:
        for t in ratio.DWELLS:
            r = 1 - 0.061*q*q - 0.012*q
            x = offset + (1 + (t-1)*r)*pi/6
            link = (q+1.5)*t/9
            for j in range(4):
                y = link - rho*x + j*pi/2
                p = abs(a + (1-a)*exp(-1j*x) - 1j*exp(1j*y))**2/4
                lo = floor(4096*p)/4096
                probes[t, q, j] = lo, lo+1/4096
    return probes


@pytest.mark.parametrize("offset", (0.0, 0.39))
def test_nonzero_even_effect_and_unknown_offset(offset):
    result = ratio.analyse(calibration(offset))
    lo, hi = result["even_rate_change"]["free_start"]
    assert lo < -0.061 < hi < 0
    if offset:
        assert "fixed_start" not in result["even_rate_change"]
        assert all(not row["rate_fixed_start"] for row in result["charge"].values())
    else:
        lo, hi = result["even_rate_change"]["fixed_start"]
        assert lo < -0.061 < hi < 0
        for key, row in result["charge"].items():
            for dwell, data in row["dwell"].items():
                lo, hi = data["residual_rad_fixed_start"]
                assert lo < (int(key)+1.5)*int(dwell)/9 < hi


def test_one_dwell_aliases_and_joint_solution():
    with ctx.workprec(128):
        c = {t: (t*arb.pi()/6).cos() for t in ratio.DWELLS}
        for t, alias in ((5, 1.5), (7, 2/3)):
            cover = ratio.cover({t: c[t]})
            assert any(lo <= 1 <= hi for lo, hi in cover)
            assert any(lo <= alias <= hi for lo, hi in cover)
        ((lo, hi),) = ratio.cover(c)
        assert 0.99999 < lo <= 1 <= hi < 1.00001
        with pytest.raises(ValueError, match="central cosine"):
            ratio.rate({6: arb(0, 0.001)})


def test_reject_broken_quadratures():
    bad = calibration()
    bad[5, 0, 0] = (0, 1/4096)
    with pytest.raises(ValueError, match="opposed preparations"):
        ratio.analyse(bad)
    with pytest.raises(ValueError, match="amplitude"):
        ratio.fringe([arb(0.5)]*4)
    bad.pop((5, 0, 0))
    with pytest.raises(ValueError, match="incomplete"):
        ratio.analyse(bad)
