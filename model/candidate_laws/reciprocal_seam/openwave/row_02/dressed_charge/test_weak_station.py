"""Audit the live supply using integer support and independently propagated words."""

from math import pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_station as f


def test_three_charged_prices_without_any_price_selection():
    h, b, q = f.s.chamber()
    d = (2*h).astype(np.int64)
    adj = f.m.w.ob.marker.geometry()[0].astype(int)
    # Columns are coefficients of 1 and sqrt(5). Omit one common normalization.
    v = np.array([0, 1, -1, 0, 0, -1, 1, 0, 0, 0, 0, 0])
    z = np.stack([5*v, adj@v], axis=1)
    np.testing.assert_array_equal(z.T@z, [[100, -20], [-20, 20]])
    u = z@[1, sqrt(5)]
    np.testing.assert_allclose(u/np.linalg.norm(u), f.m.p.reference(0))
    r = np.zeros((660, 2), dtype=np.int64)
    for row, (i, j, k) in enumerate(f.m.w.WORDS):
        if j == 0:
            r[row] = z[k]-z[i]
    w = (30*b).astype(np.int64)@r
    w = 3*w-(3*q).astype(np.int64)@w
    np.testing.assert_array_equal(w.T@w, [[2835000, -567000], [-567000, 567000]])
    np.testing.assert_array_equal(w.T@d@w, [[32683500, -9517500], [-9517500, 6536700]])
    other = d@(d@w)-20*(d@w)+90*w
    np.testing.assert_array_equal(d@other, 11*other-other[:, ::-1]*[5, 1])
    # The norm, first moment and quadratic moment determine the three weights.
    np.testing.assert_array_equal(w.T@other, [[-1215000, -729000], [-729000, -243000]])
    x, p = f.delivery()
    np.testing.assert_allclose(x, [5-sqrt(10)/2, (11-sqrt(5))/2, 5+sqrt(10)/2])
    np.testing.assert_allclose(p*27648, [11*(1+7*sqrt(2)/10)/192, 1/32,
                                         11*(1-7*sqrt(2)/10)/192], atol=1e-14, rtol=0.)
    assert abs(p[0]-f.m.launch(1)) < 1e-18


def test_neutral_transitions_really_present():
    h = f.m.w.chamber()[0].astype(object)
    # A single common word with support on every required eigenspace suffices.
    # Dropping one rationally irreducible factor leaves precisely its range.
    for factor in [f.t.COMMON, (1, -10, 20), (1, -6), (1, -12), (1, 0)]:
        e = np.eye(66, dtype=object)[0]
        u = e.copy()
        for c in f.t.polynomial([p for p in f.t.TWO if p != factor])[1:]:
            u = h@u+c*e
        assert np.any(u)
    y, py = f.neutral()
    np.testing.assert_allclose(py.sum(axis=0), f.t.spectra()[3]/66, atol=1e-15)
    np.testing.assert_allclose(y[[1, 3, 5, 12, 13]],
                               [(5-sqrt(5))/2, 3, 5-sqrt(10)/2, 6, 5+sqrt(10)/2])
    for _, _, i, j in f.isolate("ordinary")[0]:
        assert py[i, j] > .001


def test_stationary_selection_and_separation():
    v = np.array([3, 2, 6, -2])
    np.testing.assert_array_equal(f.position("ordinary")@v, np.zeros(4))
    assert f.factors(f.position("ordinary")) == [[1, 5, -17, -53, 0]]
    for setting in f.SETTINGS:
        exact, gap = f.isolate(setting)
        assert len(exact) == (4 if setting == "ordinary" else 0)
        assert gap > .00093969
        ideal = f.response(setting, times=None).sum(axis=(0, 1, 2))
        finite = f.response(setting).sum(axis=(0, 1, 2))
        # Orthogonal positions sum to a spectral probability. Individual
        # site probabilities need not be larger at finite wait.
        bound = f.delivery()[1].sum()*(pi/(f.STEP*f.TIMES*float(gap)))**2
        assert 0 < finite.sum()-ideal.sum() < bound
        if exact:
            np.testing.assert_allclose(ideal/ideal.sum(), v*v/53, atol=1e-14, rtol=0.)
            np.testing.assert_allclose(finite/finite.sum(), v*v/53, atol=1e-6, rtol=0.)
        else:
            assert not ideal.any()


def test_seven_splits_as_local_unitaries_with_all_ordered_spectators():
    # Keep every position pair at X as an orthogonal outcome. Trace out the
    # uniformly mixed input and all terminal X labels only after evolving.
    h = f.m.w.chamber()[0]/2
    waits = [expm(-1j*f.STEP*i*h) for i in range(7)]
    histories = np.stack([(w.T[:, :, None]*late[:, None, :]).ravel()
                          for w, late in zip(waits, reversed(waits), strict=True)])
    environment = histories@histories.conj().T/66
    d, b, q = f.s.chamber()
    v = b@f.m.w.source(0, f.m.p.reference(0))
    v -= q@v
    local = expm_multiply(-1j*f.STEP*d, v, start=0, stop=6, num=7)
    environment *= local@local.conj().T
    for setting, (gain, odd, triple) in f.SETTINGS.items():
        full, initial = f.a.matrix(1, gain, odd, triple)
        ref, blank = f.a.matrix(0, gain, odd, triple)
        baseline = (blank@ref@blank)/(blank@blank)
        # Remove the old fixed tag energy since the full 660-word input
        # evolves above. The three spectator energies are still present.
        full -= (baseline+f.a.prices()[1])*np.eye(len(full))
        arms = expm_multiply(-1j*f.STEP*full, initial/np.linalg.norm(initial),
                            start=0, stop=6, num=7)
        labels = [f.a.w.charges(word)[0] for word in f.a.w.register(1)]
        for copied in [True, False]:
            expected = []
            for i in range(4):
                histories = arms[:, np.array(labels) == i]
                gram = environment*(histories@histories.conj().T)
                expected.append((gram.trace() if copied else gram.sum()).real/(27648*49))
            result = f.response(setting, 7, copied).sum(axis=(0, 1, 2))
            np.testing.assert_allclose(result, expected, rtol=2e-10, atol=1e-22)
            if odd:
                plus = (arms+arms[:, f.a.w.swap(1, 1, 3)])/2
                gram = environment*(plus@plus.conj().T)
                total = (gram.trace() if copied else gram.sum()).real/(27648*49)
                assert abs(f.response(setting, 7, copied, True).sum()-total) < 1e-19


def test_calibrated_remote_arrivals():
    data = f.run()
    x, r = 5-sqrt(10)/2, (5-sqrt(5))/2
    for key, price in (("receiver", x), ("before", x), ("after", r)):
        row = data[key]
        assert row["energy"][0] < price < row["energy"][1]
        assert row["floor"] > .71
    assert data["loss"][0] < x-r < data["loss"][1]
    obs = np.array(data["joint"]["counts"])
    assert data["joint"]["failures"]+obs.sum() == f.TRIALS
    accepted = obs[0, 0, 0]
    assert accepted.sum()/obs[0].sum() > .99999
    np.testing.assert_allclose(accepted/accepted.sum(), np.array([9, 4, 36, 4])/53,
                               atol=.000094, rtol=0.)
    controls = data["controls"]
    assert controls["ordinary"]["successes"] > 10**9
    for key in ["half", "double", "even", "triple"]:
        assert controls[key]["successes"] < 200
    assert 50000 < controls["copied"]["successes"] < 120000
    assert controls["brief"]["successes"] > 10**11
    for name, probability in (("live", 8/53), ("copied", 4/53)):
        fail, minus, plus = data["parity"][name]
        assert fail+minus+plus == f.TRIALS
        assert abs(plus/(minus+plus)-probability) < .00008
