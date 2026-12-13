"""Spectral witness, native calendar, spectral port inversion and countertests."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import coo_matrix
import sympy as sp

from ....runner import check
from . import emission as m, guide, meter, modes, weigh

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
PREPARED = json.loads(Path(weigh.__file__).with_suffix(".json").read_bytes())


def test_circle_bound_with_exact_integer_polynomials():
    # x = tan(theta/2), exp(-i theta) = (1-ix)^2 / (1+x²).
    x = sp.symbols("x", real=True)
    s = 1+x*x
    deg = m.DEGREE
    p = sp.Poly(int(m.COS[0])*s**deg, x)
    for n in range(1, deg+1):
        a, b = sp.expand((1-sp.I*x)**(2*n)).as_real_imag()
        p += sp.Poly((int(m.COS[n])*a+int(m.SIN[n-1])*b)*s**(deg-n), x)
    gap = sp.Poly(10**6*s**deg, x)-p
    assert gap.degree() == p.degree() == 2*deg
    assert gap.LC() > 0 and gap.count_roots() == 0
    assert p.LC() < 0
    assert p.count_roots(-sp.oo, sp.Rational(17, 40)) == 0
    assert p.count_roots(sp.Rational(69, 125), sp.oo) == 0
    iv = meter.iv
    assert 2*iv.atan2(17, 40) > iv.mpf(".80")
    assert 2*iv.atan2(69, 125) < iv.mpf("1.01")


def test_separated_band_analytic_margin():
    iv = meter.iv
    for f in (-1, 0):
        d, g = iv.mpf(6*f+9)/108, iv.pi/4
        w = iv.sqrt(g*g+d*d/4)
        p = (g*iv.sin(w)/w)**2
        beta = 3*d/2+2*iv.atan2(d*iv.sin(w)/(2*w), iv.cos(w))
        assert p < iv.mpf(".5")
        mu = ((1-p)*iv.cos(beta)+p)/2
        assert 2*iv.atan2(mu, iv.sqrt(1-mu**2)) - m.HALF > iv.mpf("1.021")
        assert 5*d/2 < iv.mpf(".8")
        cosine = (1-p)*iv.cos(beta)-p
        reference = iv.pi/2 + 5*d/2 - iv.atan2(iv.sqrt(1-cosine**2), cosine)
        assert abs(reference-modes.reference(f)[1]) < 1e-10


def fibre(f, k, *, sweeps=1):
    """Direct two-site exponentials in an enlarged relative window."""
    d, g = (6*f+9)/108, np.pi/4
    price = np.diag([0, d])
    swap = g*np.array([[1., -1.], [-1., 1.]])
    free = expm(-1j*swap)
    wait = expm(-.75j*price)
    charged = wait @ expm(-1j*(swap+price)) @ wait
    # Include every possible exit of the trial over the requested sweeps.
    reach = modes.REACH+4*sweeps
    index = {(x, r): i for i, (x, r) in enumerate(
        product((0, 1), [r for r in range(-reach, reach+1) if r]))}

    def layer(side):
        data, rows, cols = [], [], []
        for (x, r), col in index.items():
            y = x+r
            a = x+(1 if x % 2 == side else -1)
            b = y+(1 if y % 2 == side else -1)
            for i, j in product((x, a), (y, b)):
                if a == y and i == j:
                    continue
                row = index.get((i % 2, j-i))
                if row is None:
                    continue
                out = charged[i % 2, x]*np.exp(-1j*k*(i//2))
                if a != y:
                    out *= free[j % 2, y % 2]
                data.append(out)
                rows.append(row)
                cols.append(col)
        return coo_matrix((data, (rows, cols)), shape=(len(index),)*2).tocsr()

    before = layer(0)
    sweep = layer(1) @ before
    src = [index[0, 1], index[1, -1]]
    initial = before.conj().T.toarray()[:, src]
    initial[:, 1] *= np.exp(1.25j*d)
    return index, initial, sweep


def test_independent_moments_and_tail_residuals():
    chart, _ = guide.wiring()
    for panel, original in zip(DATA["panels"], PREPARED["backgrounds"], strict=True):
        f = panel["field"]
        assert chart["layers"] == PREPARED["layers"]
        device = guide.Guide(chart["layers"], f)
        outputs = []
        for i in (0, 1):
            raw = np.zeros((guide.N, guide.N), complex)
            raw[guide.X+i, guide.X+1-i] = 1
            outputs.append(list(m.flight(device, raw)))
        means = np.zeros((m.DEGREE+1, 2), complex)
        for k in (np.pi-m.HALF/np.sqrt(3), np.pi+m.HALF/np.sqrt(3)):
            idx, launch, sweep = fibre(f, k)
            keys = np.array([idx[x, r] for x in (0, 1) for r in modes.OFFSETS])
            v = launch
            for n in range(m.DEGREE+1):
                for i in (0, 1):
                    folded = m.signal(outputs[i][n], k)
                    assert np.linalg.norm(folded.ravel()-v[keys, i]) < 1e-11
                means[n] += np.diag(launch.conj().T @ v)/2
                v = sweep @ v

        for i, marked in enumerate(panel["marked"]):
            centre = 5*guide.increment(f)/2
            z = means[:, i]*np.exp(1j*centre*np.arange(m.DEGREE+1))
            independent = (m.COS @ z.real+m.SIN @ z.imag[1:])/1e6
            record = marked["certificate"]
            assert abs(record["score"]-independent) < record["sampling"]

        for n, (k, pair) in enumerate(m.terminal_lines(f)):
            idx, launch, sweep = fibre(f, k)
            keys = np.array([idx[x, r] for x in (0, 1) for r in modes.OFFSETS])
            pitch = round((k-np.pi)*1000)
            rows = next(r["branches"] for r in original["panels"] if r["milliradians"] == pitch)
            for j, shape in enumerate(pair):
                vec = np.zeros(len(idx), complex)
                vec[keys] = shape.ravel()
                price = rows[j]["relative_phase"]+original["reference_angle"]
                assert .81 < price-5*guide.increment(f)/2 < 1.0
                assert np.linalg.norm(sweep @ vec-np.exp(-1j*price)*vec) < 1e-10
                assert sum(abs(vec[t])**2 for (_, r), t in idx.items() if abs(r) <= 7) > .98
                for i, marked in enumerate(panel["marked"]):
                    ports = marked["components"][j]["ports"][n]
                    target = abs(np.vdot(vec, launch[:, i]))**2
                    assert target > .075
                    assert max(abs(m.SIZE*entry[0]-target) for entry in ports) < 2e-9
                    assert rows[j]["relative_phase"] in m.price(ports)


def test_reports_and_controls():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    with pytest.raises(ValueError, match="reference"):
        m.witness([[0]*4]*(m.DEGREE+1), 0)
    with pytest.raises(ValueError, match="counts"):
        m.witness([[0]*4]*2, 0)
    for panel in DATA["panels"]:
        for arm in panel["marked"]:
            proof = arm["certificate"]
            assert proof["quadrature"] < .00001 and proof["lower"] > .067
            negative, positive = arm["components"]
            assert negative["inertia"][1] < 0 < positive["inertia"][0]
            assert negative["rest"][1] < positive["rest"][0]
            for j, b in enumerate(arm["components"]):
                assert b["ports"][0][0][0] > 35*panel["unmarked_at_rest"][j]
        assert sum(a["certificate"]["lower"] for a in panel["marked"])*m.HALF/(2*np.pi) > .00028
    chart, _ = guide.wiring()
    for f in (-1, 0):
        # Same writes, fields and routing with half the exchange rate.
        for i in (0, 1):
            turns = []
            for rate in (guide.RATE, guide.RATE/2):
                raw = np.zeros((guide.N, guide.N), complex)
                start = (guide.X+i, guide.X+1-i)
                raw[start] = 1
                guide.Guide(chart["layers"], f, rate).advance(raw)
                # The original close-pair test cannot distinguish these at count five.
                assert abs(weigh.close(raw)-1) < 1e-12
                turns.append(abs(raw[start])**2)
            assert turns[0] < .126 and turns[1] > .621
