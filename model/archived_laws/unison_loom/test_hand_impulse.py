"""Tests of hand recoil, independent household selection and continuous exclusions."""
from itertools import product

import numpy as np
import pytest

from . import hand_impulse as hi, load_signal


def direct(data, amount):
    score = 0.
    for observations in data:
        terms = []
        for bits in product([0, 1], repeat=2*len(observations)):
            levels = np.cumsum(np.subtract(bits[::2], bits[1::2]))
            terms.append(sum(y*amount*h-w*(amount*h)**2/2
                             for h, (y, w) in zip(levels, observations, strict=True)))
        score -= np.logaddexp.reduce(terms)-np.log(len(terms))
    return score


def test_lazy_walk_against_all_branches():
    data = np.array([[[1., 2.], [-1., 2.], [1., 1.]],
                     [[.2, 1.], [0., 0.], [0., 0.]],
                     [[-.5, 1.], [.7, 2.], [0., 0.]]])
    x = np.linspace(0., 2., 11)
    actual = np.array([direct(data, k) for k in x])
    np.testing.assert_allclose(hi.evidence(data, x), actual, atol=1e-12)
    envelope = hi.evidence(data, x[:-1], x[1:])
    for value in (x[:-1], x[1:], x[:-1]+.067):
        assert np.all(envelope <= hi.evidence(data, value)+1e-10)
    assert hi.exclude(data) is None
    with pytest.raises(ValueError):
        hi.evidence(data, .3, .2)


def test_cut_identity_and_disjoint_reports():
    p = hi.measurements("L2-7093")
    use = hi.independent(p)
    assert len(use) == 101
    for i in use:
        assert not set(use).intersection(p.adjacent[i])
    visits = load_signal.Visits(p.name, reverse=True)
    rng = np.random.default_rng(128)
    for t, sources in enumerate(p.donors):
        # Propagate opposite one-bit labels. Strict contacts carry neither.
        z = rng.integers(2, size=visits.n)
        delta = np.zeros_like(z)
        levels = z.copy()
        for k, (i, j) in enumerate(visits.pair):
            u, v, x, *_ = visits.raw[t*visits.M+k]
            if abs(u-v) == 1 and x != u:
                flux = levels[i]-levels[j]
                delta[i] += flux
                delta[j] -= flux
                levels[i], levels[j] = levels[j], levels[i]
        np.testing.assert_array_equal(delta, z-z[sources])
        labels = [i for h in use if sources[h] != h for i in (h, sources[h])]
        assert len(set(labels)) == len(labels)
        assert delta.sum() == 0


def test_conditioning_and_both_electric_copies():
    panels = [hi.measurements(f'L2-{s}') for l, s in hi.BOOKINGS if l == 2]
    p = panels[0]
    c, o = [hi.measurements(p.name, m) for m in ['closing', 'opening']]
    np.testing.assert_allclose(p.residual[:-1], (c.residual[:-1]+o.residual)/2, atol=1e-12)
    np.testing.assert_array_equal(p.residual[-1], c.residual[-1])
    for h in hi.independent(p):
        r, w = hi.segment(p, h).T
        ix = np.cumsum(p.donors[:, h] != h)
        # Compare with uncompressed Gaussian densities for a whole path.
        k = np.sin(np.arange(len(r)+1))
        mean = k[ix]
        before = p.precision @ (p.residual[:, h]*mean-mean**2/2)
        assert before == pytest.approx(k[1:] @ r-k[1:]**2 @ w/2, abs=1.e-10)
    d = hi.chains(panels)
    assert d.shape == (368, 29, 2)
    result = hi.evidence(d, [0., 5/6, 5/54, 5/60])
    np.testing.assert_allclose(result, [0, 540.74104, 7.998006, 5.239775], atol=1e-5)
    upper = hi.exclude(d)
    assert 5/60 < upper < 5/54
    assert np.min(hi.evidence(d, np.linspace(upper, .2, 32))) > hi.LIMIT
    assert hi.evidence(hi.chains(panels, True), 5/6)[0] > hi.LIMIT
