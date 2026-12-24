"""Phase removal, information by independent integration and full archive check."""
from itertools import permutations
import json

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import rice

from . import blind, ruler


def test_polar_likelihood_and_constant_fit():
    r = np.array([.032, .5, 1.4, 3., 5., 7.])
    s = np.sqrt(3.)
    for a in (0., .75, 2.):
        target = rice.logpdf(r, a/s, scale=s) - rice.logpdf(r, 0, scale=s)
        np.testing.assert_allclose(blind.relative(r, a), target, atol=1e-13, rtol=0)
    assert blind.fit_constant(np.ones(7)) == 0
    assert blind.fit_constant(np.full(7, 9.)) == 2
    trial = np.array([.5, 1.7, 2.7, 3.7, 4.1])
    ans = blind.fit_constant(trial)
    assert 0 < ans < 2
    grid = np.linspace(0, 2, 501)
    assert blind.relative(trial, ans).sum() >= blind.relative(trial, grid[:, None]).sum(1).max()


def test_independent_fisher_integral():
    s, eps = np.sqrt(3.), 1.e-5
    def logp(r, a):
        return rice.logpdf(r, abs(a)/s, scale=s)
    def integrand(r, a):
        delta = (logp(r, a+eps)-logp(r, a-eps))/(2*eps)
        return delta**2*np.exp(logp(r, a))
    for a in (0., .2, 1., 1.27044, 2.):
        integral = quad(integrand, 0., 35., args=(a,), epsabs=1e-10)[0]
        assert blind.information(a) == pytest.approx(integral, abs=1e-9)
    assert blind.information(0.) == 0.
    out = blind.scale()
    assert out["C"] == pytest.approx(.2847305066, abs=1e-9)
    assert out["t"] == pytest.approx(.63521978, abs=1e-6)


def test_independent_phases_and_lifts(monkeypatch):
    data = ruler.sample("L1-6092")
    row = blind.trial("L1-6092")
    # Only the two halves, ring label and raw complex detector are accessible.
    cols = {k: data[k].copy() for k in ("x", "n", "path", "raw")}
    cols["raw"] *= np.exp(1j*np.arange(len(cols["raw"])))
    cols["x"][::2] *= -1
    cols["n"][::3] *= -1
    monkeypatch.setattr(ruler, "sample", lambda _: cols)
    alt = blind.trial("L1-6092")
    for key in ("radius", "t", "scalar", "spatial", "misplaced"):
        np.testing.assert_allclose(abs(row[key]), abs(alt[key]), rtol=0, atol=2e-14)


def test_support_and_archive_replay():
    table = blind.run()
    expected = json.loads((blind.HERE / "blind.json").read_bytes())
    m = ruler.ports.M[list(ruler.LABELS)]
    gram = m@m.T
    np.testing.assert_allclose(gram[~np.eye(3, dtype=bool)], -1/np.sqrt(5), atol=1e-14)
    for label, n in (("L1", 120), ("L2", 600), ("shorter", 450)):
        panel = table[label]
        assert panel["n"] == n
        for a, b, c in permutations("015"):
            for suffix in (a+b+c, b+a+c):
                assert panel["path_counts"][a+b+c+suffix] > 0
        assert panel["log_advantage"]["antipodal"] == 0
        for k, x in panel["log_advantage"].items():
            assert x == pytest.approx(expected[label]["log_advantage"][k], abs=1e-9)
