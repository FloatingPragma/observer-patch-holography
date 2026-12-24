"""Cross-check the moving phase sum using loads, reversed signs and direct angles."""
from itertools import product

import numpy as np
import pytest

from . import exchange_frames as ef, exchange_sum as es


@pytest.fixture(scope="module")
def observed():
    return es.panel()


def test_selection_and_exact_roots(observed):
    d, counts = observed
    assert len(d) == 1473 and sum(row["total"] for row in counts.values()) == 1551
    assert (d["age"][:, 0] == 1).sum() == 1292
    first = 0
    for key, summary in counts.items():
        rows = d[first:first+summary["used"]]
        first += len(rows)
        info, _, signs, _ = es.booking(key)
        t = rows["write"]-1
        raw = es.sphere._codes(info).reshape(320,-1,3)
        opening = raw[rows["origin"], t, 0].astype(int)//27-1
        # The following opening (or the final tuple) independently fixes
        # which mark survived. Follow the reciprocal pair in both directions.
        series = np.column_stack([raw[:, :, 0]//27, info["final_loads"]])
        np.testing.assert_array_equal(series[rows["end"], t+1]-1, opening)
        np.testing.assert_array_equal(rows["origin"][:, ::-1], rows["end"])
        assert np.all(abs(opening[:, 0]) == 1) and not opening[:, 1].any()
        assert len(set(zip(t.ravel(), rows["end"].ravel()))) == 2*len(rows)
        np.testing.assert_array_equal(rows["plus"], signs[t, rows["end"]] == 1)
        for group, charge in (("vacancy", -1), ("double", 1)):
            examples = summary[group]
            assert set(examples) == {"(1, 1)", "(1, 2)", "(2, 2)"}
            for ages, example in examples.items():
                roots = []
                for time, i, j in example["rows"]:
                    select = (t[:, 0]+1 == time) & (rows["origin"][:, 0] == i)
                    assert select.sum() == 1 and opening[select, 0].item() == charge
                    pair = rows[select][0]
                    assert pair["end"][0] == j and str(tuple(map(int, pair["age"]))) == ages
                    angle = np.angle(pair["cross"])-np.pi*pair["age"]/6
                    candidates = [0., 2*angle[0], 2*angle[1], 2*sum(angle)]
                    roots.append(np.exp(1j*np.array(candidates)))
                margin = min(abs(roots[0][i]-roots[1][j])
                             for i,j in product(range(4), repeat=2) if i+j)
                assert margin == pytest.approx(example["margin"]) and margin > .015


def test_independent_support():
    # Compare against a direct scan of the free twist and total angle.
    rng = np.random.default_rng(216)
    z = (rng.normal(size=(28, 2))+1j*rng.normal(size=(28, 2)))/7
    z[:2] = 0.
    weights = rng.normal(size=(2, 11))
    for lo,hi in ((0., 0.), (6., 6.7), (-5., 8.)):
        exact = es.support(z, *weights, lo, hi)
        sampled = np.full_like(exact, -np.inf)
        for total in np.linspace(lo, hi, 513):
            # Reconstruct the two quadratures at free twists 0 and pi/2.
            coef = [np.real(z*np.exp(-1j*np.array([u,total-u])))@weights
                    for u in (0., np.pi/2)]
            sampled = np.maximum(sampled, np.hypot(*coef))
        assert np.all(sampled <= exact)
        np.testing.assert_allclose(sampled, exact, rtol=0., atol=1.e-4)
    with pytest.raises(ValueError):
        es.support(z, *weights, 1., 0.)


def test_no_outcome_leak_and_unrestricted_split(observed):
    d = observed[0]
    quiet = d["age"].sum(axis=1)-2
    lo = quiet*.49-.1
    hi = quiet*.60+.1
    w, cut, stake = es.instrument(d, lo, hi)
    flipped = d.copy()
    flipped["plus"] = ~d["plus"]
    for x,y in zip((w, cut, stake), es.instrument(flipped, lo, hi), strict=True):
        np.testing.assert_array_equal(x, y)
    assert np.min(1+stake[:, None]*(w@es.BITS.T-cut[:, None])) > 0
    for frac in [0., .3, 1.]:
        total = lo+frac*(hi-lo)
        for angle in [0., 2., 4., 7.]:
            phase = np.column_stack([np.full(len(d), angle), total-angle])
            p = d["offset"]+(d["cross"]*np.exp(-1j*phase)).real
            assert np.all((w*p).sum(1) <= cut)
    # Opposite rotations leave the two predicted signs unchanged if
    # a compensating amount is reassigned to the outgoing arms.
    turn = np.linspace(-7., 8., len(d))[:, None]*[1., -1.]
    initial = es.RATE*d["age"]
    p = d["cross"]*np.exp(-1j*initial)
    changed = (d["cross"]*np.exp(1j*turn))*np.exp(-1j*(initial+turn))
    np.testing.assert_allclose(p, changed, rtol=0., atol=2.e-14)


def test_wait_only_and_contamination(observed):
    d = observed[0]
    curve = es.sweep(d)
    assert 9.05 < curve[0] < 9.07
    assert curve[4] > np.log(1000) > curve[5]
    assert 6.72 < es.sweep(d, .1)[0] < 6.75
    assert 8.47 < es.sweep(d[d["age"][:, 0] == 1])[0] < 8.50
    fresh = d[(d["age"] == 1).all(axis=1)]
    assert len(fresh) == 504 and 3.73 < es.score(fresh, 0., 0.)[0].sum() < 3.75
    assert 5.36 < es.sweep(d[d["write"][:, 0] > 1])[0] < 5.40
    assert 5.11 < es.sweep(d[329:])[0] < 5.14
    assert es.common(d) == [[17*np.pi/128, 25*np.pi/128]]


def test_rate_and_phase_grids(observed):
    d = observed[0]
    out = es.two_rates(d, cells=12)
    assert any(lo <= es.RATE <= hi for lo,hi in out["silent"])
    assert any(lo <= 2*es.RATE <= hi for lo,hi in out["final_sum"])
    # The common-turn model supplies a sum inside each interval by direct
    # substitution. No bet against that cell should be profitable.
    q = d["age"].sum(axis=1)-2
    p = q*es.RATE+2*es.RATE
    value,_ = es.score(d, p-.005, p+.007)
    assert np.max(abs(value)) < 1.e-11


def test_fixed_frame_parity(observed):
    d, counts = observed
    summary = ef.frames(d, counts)
    assert summary["fresh"] == 146
    assert .12 < summary["zero_turn"] < .13
    assert summary["common"][0][0] == 0.
    k = 0
    for key, c in counts.items():
        rows = d[k:k+c["used"]]
        k += c["used"]
        info, *_ = es.booking(key)
        t = rows["write"][:, 0]-1
        series = np.column_stack([es.sphere._codes(info).reshape(320,-1,3)[:, :, 0]//27,
                                  info["final_loads"]])
        marks = series[rows["end"][:, 0], t+1]-1

        def angle(i, j, s, mark):
            hit = (t+1 == s) & (rows["origin"][:, 0] == i)
            a, = rows[hit, 0]
            assert a["age"] == 1 and a["end"] == j and marks[hit].item() == mark
            return 2*(np.angle(a["cross"])-np.pi/6)

        report = summary["histories"][key]
        for kind, mark in [("vacancies", -1), ("doubles", 1)]:
            eta = []
            for i, j, s, r in report[kind]["trace"]:
                x, y = angle(i, j, s, mark), angle(j, i, r, mark)
                eta.append(np.array([0., x, y, x+y]))
            gap = min(abs(1-np.exp(1j*(eta[0][i]-eta[1][j])))
                      for i, j in product(range(4), repeat=2) if i+j)
            assert gap == pytest.approx(report[kind]["gap"]) and gap > .09

        # A reversal uses the negative of the angle for the recorded direction.
        path = report["path"]
        assert len(path) % 2 and len(path) == len(set(path))
        angles = []
        for i, j, s in zip(path, path[1:]+path[:1], report["signed_writes"], strict=True):
            if s > 0:
                angles.append(angle(i, j, s, report["mark"]))
            else:
                angles.append(-angle(j, i, -s, report["mark"]))
        # Recompute the nearest reflected phase to a half turn by enumeration.
        dist = min(abs(1+np.exp(1j*np.dot(bits, angles)))
                   for bits in product(range(2), repeat=len(path)))
        assert dist == pytest.approx(report["cycle_gap"]) and dist > .00044
        margin, (i, j), s, r = report["bridge"]
        x, y = angle(i, j, s, -1), angle(i, j, r, 1)
        assert min(abs(1+np.exp(1j*z)) for z in [0., x, -y, x-y]) == pytest.approx(margin)
        assert margin > 1.
