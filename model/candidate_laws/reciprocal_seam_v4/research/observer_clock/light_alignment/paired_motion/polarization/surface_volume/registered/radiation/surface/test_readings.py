"""Check both boundary readers and the effect of one actual-exchange stroke."""

import numpy as np
import pytest

from . import live, slab


def test_reserve():
    total = 0
    for n, d, trials in slab.run():
        for (lo, hi), length, tests in trials:
            assert length == d and lo < d/n < hi and hi-lo < 1.4e-5
            for row in tests:
                assert row["gap"] > .000235
                assert row["residual"] <= row["bound"] < 29/n**2
                total += 1
    assert total == 54


def test_refuse_wrong_boundary_records():
    n = 16
    short = slab.impulses(n, 8)[0]
    long = slab.impulses(n, 24)[1]
    short[1:] = long[1:]
    with pytest.raises(ValueError, match="depth prediction"):
        slab.analyse(n, short)
    with pytest.raises(ValueError):
        slab.infer(n, np.zeros(400))
    with pytest.raises(ValueError):
        slab.infer(n, short[0, :20])


def test_live_calibration():
    # The signed AB current contributes minus seven times its value to
    # Bernhard's uncorrected tree sum. Independently integrate the contact time.
    for nodes in (16, 48):
        profiles = {(k, width): row for k, width, row in live.profiles(nodes)}
        for w, target in zip((3, 6, 30), (.00684318944, .00663852502, .00291592765),
                             strict=True):
            diff = profiles["AC", w][0]-profiles["AD", w][0]
            assert abs(-7*diff-target) < 1e-10
    x, p = np.polynomial.hermite_e.hermegauss(64)
    t, dt = np.polynomial.legendre.leggauss(40)
    for k, mean, jump in zip(("AD", "AC", "BD", "BC"), (-161, -77, 239, 323),
                             (4, 4, -4, -4), strict=True):
        for w in (3, 6, 30):
            expect = 0
            for sign in (-1, 1):
                detune = jump*(mean/162+w*x+sign+jump/2)/108
                omega = np.hypot(np.pi/4, detune)
                pop = (np.pi/4*np.sin(np.outer((1+t)/2, omega))/omega)**2
                expect += sign*jump/2*(dt @ pop @ p)/(2*np.sqrt(2*np.pi))
            assert abs(expect-profiles[k, w][1]) < 1e-12


def test_live_recovery_and_weak_drive():
    cases = 0
    for _, rows in live.run():
        for label, _, miss, err, raw in rows:
            assert miss < err < .0243 < .134 < raw
            if label == "BC":
                assert err > .0103
            else:
                assert err < .000286
            cases += 1
    assert cases == 48
    with pytest.raises(ValueError, match="Unresolved"):
        live.recover(np.zeros(128), 0., 1/9, live.RATE)
