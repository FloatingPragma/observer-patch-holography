"""Independent first-write, imprecision, covariance and receipt checks."""
import json

import numpy as np
from numpy.polynomial.hermite_e import hermegauss
import pytest

from . import lapse as l
from . import ruler


def test_first_write_and_separated_reports():
    info, tape, _, _ = l.receive(l.HERE/"records"/"L2-7093")
    actual = l.read(info, tape)
    first = ruler.settings(info, tape["lo"][0], tape["hi"][0])
    np.testing.assert_array_equal(actual["corners"], first["faces"])
    np.testing.assert_allclose(actual["theta"][0], first["phase"]/2, atol=1e-14)
    np.testing.assert_allclose(actual["w"][0], (first["x"]*first["n"]).sum(axis=1), atol=1e-14)
    # Replacing the measured closing and trace cannot change the reference.
    poisoned = dict(tape, rate=np.zeros_like(tape["rate"]), close=tape["close"]+1.)
    check = l.read(info, poisoned)
    np.testing.assert_array_equal(check["w"], actual["w"])
    assert np.all(check["y"] == 0.) and np.all(check["square"] == -1.5)
    # Change a single seam by two at write 4. Opening 5 first sees the effect.
    face = np.flatnonzero(actual["corners"] == 43)[0]
    edge = np.flatnonzero(actual["c"][:, face])[0]
    altered = dict(tape, close=tape["close"].copy())
    altered["close"][3, edge] += 2.
    shifted = l.read(info, altered)
    expected = np.outer(np.arange(24) >= 4, actual["c"][edge])/6
    np.testing.assert_allclose(shifted["measured"]-actual["measured"], expected, atol=1e-14)
    np.testing.assert_array_equal(shifted["square"], actual["square"])
    np.testing.assert_array_equal(shifted["w"], actual["w"])


def test_covariance_from_elementary_error_columns():
    info, _, _, _ = l.receive(l.HERE/"records"/"L1-7092")
    c = l.incidence(info)[1][:, :8]
    t, m = 6, c.shape[1]
    # Columns for the physical closing, lower and upper errors at each update.
    cumulative = np.tri(t, t-1, k=-1)
    column = np.sqrt([3., 6., 6.])*[.5, .25, .25]
    J = np.kron(np.kron(cumulative, c.T), column[None, :])/6
    sigma = J @ J.T
    assert np.any(sigma < 0) and np.any(sigma > 0)
    v = sigma.diagonal()
    np.testing.assert_allclose(v, np.repeat(np.arange(t)/4, m), atol=1e-15)
    mu = np.sin(np.arange(t*m)*.87)
    g = np.cos(np.arange(t*m)*.34)
    # Integrate cosine products with the characteristic function of J times noise.
    a = -.5*(v[:, None]+v[None, :])
    second = .5*(np.exp(a+sigma)+np.exp(a-sigma))*np.exp(-a)
    dense = np.outer(mu, mu)*(second-1) + np.diag(.75*np.exp(v))
    measured = l.variance(g.reshape(t, m), mu.reshape(t, m), c)
    assert measured == pytest.approx(g @ dense @ g, rel=1e-13)


def test_both_readings_at_last_write_by_quadrature():
    x, p = hermegauss(40)
    p = p/np.sqrt(2*np.pi)
    weight = p[:, None, None]*p[None, :, None]*p[None, None, :]
    v, theta = 23/4, 1.4
    for w in [-.81, 0., .6]:
        b = 2*w*np.exp(-1j*theta)+np.sqrt(3)*(x[None, :, None]+1j*x[None, None, :])
        y = np.exp(v/2)*(np.exp(1j*(theta+np.sqrt(v)*x[:, None, None]))*b).real/2
        q = (np.abs(b)**2-6)/4
        assert np.sum(weight*y) == pytest.approx(w, abs=2e-12)
        assert np.sum(weight*q) == pytest.approx(w*w, abs=2e-12)
        assert np.sum(weight*(y-w)**2) == pytest.approx(.75*np.exp(v)+w*w*(np.cosh(v)-1))
        assert np.sum(weight*(q-w*w)**2) == pytest.approx(2.25+3*w*w)


def test_saved_panels_and_weights():
    result = l.run()
    saved = json.loads((l.HERE/"lapse.json").read_text())
    assert result["receipts"] == saved["receipts"]
    assert result["omit"] == "L2-6093"
    audit = result["audit"]
    assert audit["corner"] == 43 and len(audit["writes"]) == 24
    assert audit["scores"]["all"]["signed_vs_absolute"] is None
    for name, count in [("L1", 1710), ("L2", 14400), ("shorter", 10800)]:
        assert result[name]["n"] == count
        assert result[name]["negative"] == saved[name]["negative"]
        for subset in ("all", "after_first"):
            for key, s in result[name][subset].items():
                assert s == pytest.approx(saved[name][subset][key], rel=1e-9, abs=1e-9)
                assert s["coefficient"]/s["se_rival"] == pytest.approx(s["deviation_rival"])
                assert (s["coefficient"]-1)/s["se_reference"] == pytest.approx(s["deviation_reference"])
