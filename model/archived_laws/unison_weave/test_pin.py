"""Independent finite checks of the pin calibration statistics."""
import json

import numpy as np
import pytest
from scipy.stats import ttest_1samp

from . import pin


def _tape():
    # Choose unrelated gains and arbitrary nonthermal, history-dependent drift.
    rng = np.random.default_rng(611)
    m, h, s = .43, .29, .48
    T, q = 49, 5
    x = rng.normal(size=q)*300
    columns, errors, signal = [], [], []
    edge = rng.normal(size=(T+1, 7))
    eps = rng.normal(size=(T, 3, q))/np.sqrt(s)
    kicks = rng.normal(size=(T, q))*np.sqrt(s/2)
    for j in range(T):
        p = np.sin(x) + 3*j + 1
        y = p + eps[j, 1]/np.sqrt(2)
        opened = m*x + eps[j, 0]
        x = x+h*p+kicks[j]
        closed = m*x + eps[j, 2]
        columns.append(np.stack((opened, y, closed, np.zeros(q)), axis=1))
        if j:
            w = columns[j-1][:, 1]
            w = w/np.linalg.norm(w)
            errors.append(w @ (eps[j, 2]-eps[j, 0]+m*kicks[j]-m*h*eps[j, 1]/np.sqrt(2)))
            signal.append(w @ y)
    return dict(rate=np.stack(columns), close=edge[1:], lo=edge[:-1], hi=edge[:-1]), m*h, eps, errors, signal


def test_independent_errors_and_student():
    tape, a, eps, errors, signal = _tape()
    stats = pin.statistics(tape)
    assert stats["edge"][1] == 0.
    np.testing.assert_allclose(stats["pin"][1], np.sum((eps[:-1, 2]-eps[1:, 0])**2))
    assert stats["pin"][0] == 48*5
    actual = pin.test(stats["drift"], a)
    ref = ttest_1samp(errors, 0.)
    np.testing.assert_allclose([actual["t"], actual["p"]], [ref.statistic, ref.pvalue], atol=1e-10)
    for alpha in (.05, .2):
        lo, hi = pin.interval(stats["drift"], alpha)[0]
        for bound in (lo, hi):
            p = ttest_1samp(np.asarray(errors)+(a-bound)*np.asarray(signal), 0.).pvalue
            np.testing.assert_allclose(p, alpha, atol=1e-10)
    tape["rate"][0, 0, 3] = 1.
    with pytest.raises(ValueError, match="unlaunched"):
        pin.statistics(tape)


def test_unbounded_intervals():
    # Uninformative directions and disjoint confidence rays are retained.
    assert pin.interval([1, 0., 1., 1., 1., 1.]) == [[None, None]]
    two = pin.interval([10, 10., 0., 10., 0., 10.])
    assert len(two) == 2 and two[0][0] is None and two[1][1] is None
    assert two[0][1] < 0 < two[1][0]
    assert pin.interval([10, 0., 0., 10., 0., 10.]) == [[None, None]]


def test_exact_sine_errors():
    tape, a, eps, *_ = _tape()
    r = tape["rate"]
    y = (r[:-1, :, 2]+r[1:, :, 0])/2
    observed = np.diff(y, axis=0)-a*r[1:-1, :, 1]
    steps = len(observed)
    D = np.diff(np.eye(steps+1), axis=0)
    low = pin.statistics(tape)["low"]
    assert len(low) == 3
    eigen, U = np.linalg.eigh(D @ D.T)
    for i, (_, lam, ff, fr, rr) in enumerate(low):
        np.testing.assert_allclose(lam, eigen[i], atol=1e-13)
        np.testing.assert_allclose(ff-2*a*fr+a**2*rr, np.sum((U[:, i] @ observed)**2),
                                   atol=5e-10, rtol=1e-10)


def test_report_and_bounds():
    data = json.loads(pin.HERE.joinpath("pin.json").read_bytes())
    for name in ("arc", "weave"):
        for level, result in data[name].items():
            rows = result["trials"]
            assert len(rows) == 4
            rebuilt = pin.summarize(rows)
            np.testing.assert_allclose(rebuilt["interval"], result["all"]["interval"])
            assert rebuilt["projections"] == rebuilt["writes"]-len(rows)
            assert result["checks"]["zero"]["t"] > 5.
            assert result["checks"]["registered"]["p"] > .05
            assert result["checks"]["other_level"]["t"] * (1 if level=="1" else -1) > 2.
            assert all(t["receipts"]["first"]["active_sha256"] ==
                       t["receipts"]["last"]["active_sha256"] for t in rows)
            bound = rebuilt["recoil"]
            if level == "2":
                assert 0 < bound["abs_pin"][0] < .18 < bound["abs_pin"][1]
                assert bound["abs_drift"][0] < 1/3 < bound["abs_drift"][1]
                assert bound["s"][0] < 1/3 < bound["s"][1]
                assert bound["q"][0] < .0114 < bound["q"][1]


def test_replay_weave():
    trial = pin.load(pin.HERE/"records"/"L1-7302", "weave", 1, 7302)
    row = json.loads(pin.HERE.joinpath("pin.json").read_bytes())["weave"]["1"]["trials"][0]
    assert row["key"] == trial["key"]
    for k in ("pin", "edge", "drift", "low"):
        np.testing.assert_allclose(row["stats"][k], trial["stats"][k])
