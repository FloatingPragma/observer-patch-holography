"""Independent propagation, spectral bounds, clock conversion and detector controls."""

from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from ...openwave.row_02 import planck
from . import audit, guide, read
from .__main__ import replay


@pytest.fixture(scope="module")
def result():
    return replay()


def test_detector_records(result):
    reports, records = result
    assert len(records) == len(reports) == 12
    assert all(r["passed"] == 6 and r["agreement"] for r in reports)
    assert all(not r["could_be_stationary"] and r["flipped"][1] < -.14 for r in reports)
    assert all(r["biased"][1] < .0007 for r in reports)
    for row in reports:
        lo, hi = audit.isolate(row["n"], 30)
        for endpoint in (lo, hi):
            line = (pi/16)*sqrt(float(endpoint))/2**row["n"]
            assert row["price"][0] < line < row["price"][1]
    # Every numeric count has a simultaneous allowance, including the controls.
    assert sum(1+sum(len(v) if isinstance(v, list) else 1 for v in x.values())
               for x in records) < read.BUDGET


def test_bad_inputs(result):
    row = result[1][0]
    for changes in (dict(first=0), dict(calibration=[1000]*3), dict(n=7), dict(pushes=[])):
        with pytest.raises(ValueError):
            read.infer(dict(row, **changes))
    with pytest.raises(ValueError):
        guide.modes(8, digits=30)
    with pytest.raises(ValueError):
        read.hits(read.DRAWS+1)
    with pytest.raises(ValueError):
        audit.isolate(0)


@pytest.mark.parametrize("n", [8, 16])
def test_matrix_exponential(n):
    k = np.eye(3)/2**n
    for phase, repeat, controls in [
            (np.zeros(3), 1, {}), (np.zeros(3), 2, {}), (np.zeros(3), 3, {}),
            (np.zeros(3), 1, dict(flip=True)), (np.zeros(3), 1, dict(bias=guide.FIELD)),
            *((v, 1, {}) for v in k)]:
        h = guide.matrix(n, phase, **controls)
        u = expm((-1j*repeat*2**n)*h)
        expected = guide.transit(n, repeat, pushed=bool(np.any(phase)), flip="flip" in controls,
                                 biased="bias" in controls)
        for label in (0, 1):
            v, w = guide.profile(n, label)
            other = guide.profile(n, 1-label)[1]
            z = np.vdot(w, u @ v)
            assert abs(np.vdot(other, u @ v)) < 1e-10
            if "bias" in controls:
                assert abs(abs(z)**2-expected) < 1e-10
            else:
                assert abs(z+1j*expected) < 1e-10


def test_brackets_and_independent_precision():
    for n in (1, 2, 8, 16, 32, 64, 128, 202):
        a, b = audit.bracket(n)
        assert a <= b and float(a) >= 2.25
        if n <= 16:
            t = np.eye(n)-2*np.eye(n, k=-1)
            exact = np.linalg.inv(t)
            assert abs(4**n/np.sum(exact**2)-float(a)) < 1e-10
            assert abs(4**n/(exact[:, 0] @ exact[:, 0])-float(b)) < 1e-10
        if n >= 8:
            ctx, _, terms = guide.modes(n)
            value = (terms[0][0]*16/ctx.pi*2**n)**2
            lo, hi = audit.isolate(n, steps=48)
            assert ctx.mpf(lo.numerator)/lo.denominator < value < ctx.mpf(hi.numerator)/hi.denominator
    for pushed in (False, True):
        for j in (1, 3):
            assert abs(guide.transit(202, j, pushed=pushed) -
                       guide.transit(202, j, pushed=pushed, digits=190)) < 1e-13


def test_depth_independent_exclusion():
    above, below = audit.physical_bounds()
    assert above > 760000**2 and below < 440000**2
    for n, endpoint, tick, limit in ((72, 0, 5.40e-44, 760000), (73, 1, 5.39e-44, 440000)):
        phase = pi/16*sqrt(audit.bracket(n)[endpoint])/2**n
        reading = planck.ev(phase, 1, tick_seconds=tick)
        assert reading > limit if n == 72 else reading < limit


def test_common_offset_exclusion():
    report = audit.spacing_test()
    assert report["boxes"] == 288
    assert report["largest_below"] < 16.791 < report["reference"][0]
    assert report["smallest_above"] > 16.998 > report["reference"][1]
    # Independently diagonalize the inverse, scaled to keep the largest value finite.
    # Its largest singular value gives the reciprocal normalized price.
    def value(n):
        i = np.arange(n)
        a = i[:, None]-i
        inv = np.where(a >= 0, np.exp2(a-n), 0.)
        return np.exp2(-n)/np.linalg.svd(inv, compute_uv=False)[0]
    lines = {n: value(n) for n in range(1, 40)}
    boxes = dict(audit.spacing_boxes())
    for a in range(1, 21):
        for b in range(1, 9):
            for c in range(1, 12):
                x, y, z = (lines[j] for j in (a, a+b, a+b+c))
                ratio = (x-z)/(y-z)
                if b >= 5:
                    assert ratio >= 24
                else:
                    lo, hi = boxes[min(a, 8), b, min(c, 9)]
                    assert float(lo)-1e-10 <= ratio <= float(hi)+1e-10


def test_parity_and_push():
    n = 8
    parity = np.kron(np.eye(2*n)[::-1], np.eye(2))
    for k in (np.array([.3, .7, -.1]), np.array([pi, 0, pi])):
        h = guide.matrix(n, k)
        assert np.allclose(parity @ h @ parity, guide.matrix(n, -k))
        assert np.linalg.norm(h, ord=2) < pi
        assert np.linalg.norm(h-h.conj().T) < 1e-13
    # Check the prediction on a small but nonzero gradient against a direct curvature.
    m = np.linalg.eigvalsh(guide.matrix(n))[2*n]
    v = np.linalg.eigvalsh(guide.matrix(n, [1e-5, 0, 0]))[2*n]
    assert abs((v*v-m*m)*1e10-(pi/8)**2) < 1e-7
