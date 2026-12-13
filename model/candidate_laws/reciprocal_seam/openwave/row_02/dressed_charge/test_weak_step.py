"""Direct traces over labeled ports and a two-site pulse calculation."""

from itertools import permutations
import json
from math import cos, sin, sqrt

import mpmath as mp
import numpy as np

from . import weak_step as s

c = s.c


def test_observers():
    record = json.loads(s.OUT.read_bytes())
    assert record == s.run()
    assert record["source"] == json.loads(s.rail.OUT.read_bytes())["source"]
    _, least, _, _, w = s.opening()
    r = record["readings"]
    for field in ("phase_rate", "response_rate"):
        assert r[field][0] < w/4 < r[field][1]
    assert 254.21 < r["inverse_response"][0] < 4/w < r["inverse_response"][1] < 254.26
    assert .99995 < r["prediction"] < r["measured"][0]
    assert r["signs"]["fidelity"] > .99999
    assert .49998 < r["copy"]["fidelity"] < .50002
    for bank, signs in (("arrival", "signs"), ("marked", "copy")):
        assert sum(r[signs]["pairs"]) == r[bank]["yes"]
        assert s.read(r[bank])[0] > r["prediction"]
    for label in ("phase", "arrival", "plus", "minus", "marked"):
        a = r[label]
        assert a["yes"]+a["no"]+a["refused"] == a["launch"]
        assert abs(a["launch"]/s.TRIALS-least) < s.radius(s.TRIALS)
    alt = r["controls"]
    assert s.read(alt["changed"])[1] < .26
    assert s.read(alt["repeated"])[0] > .92
    assert s.read(alt["idle"])[0] < .5 < s.read(alt["idle"])[1]


def test_label_resolved_contacts():
    # Order R,G,B,D,L. D is explicit. No averaging of the marginal colours.
    words = np.array(list(permutations(range(12), 5)))
    rgb, lower = words[:, :3], words[:, 4]
    adj = c.angular.w.ob.marker.geometry()[0]
    eye = np.eye(12)
    slow = (adj-5*eye) @ (adj+eye) @ (adj+sqrt(5)*eye)
    frame = np.column_stack([np.ones(12), slow[:, s.rail.PORTS]])
    blank = np.linalg.det(frame[rgb])
    blank /= np.linalg.norm(blank)/sqrt(8)
    rank = {tuple(t): i for i, t in enumerate(c.TRIPLES)}
    where = np.array([rank[tuple(t)] for t in np.sort(rgb, axis=1)])*9+lower-(rgb < lower[:, None]).sum(axis=1)
    sign = np.sign((rgb[:, 1]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 1]))
    basis = c.line_basis(1)[where]*sign[:, None]/sqrt(48)
    labels = np.zeros((len(words), 12), dtype=int)
    labels[np.arange(len(words))[:, None], words] = [1, 2, 3, 6, 5]
    q, _, d, e, w = s.opening()
    full = []
    for j, site in enumerate(s.rail.PORTS):
        flags = labels[:, site]
        stay = np.zeros((4, 4))
        for value in (0, 1, 2, 3, 5, 6):
            p = np.sum(blank[np.where(flags == 5, 0, flags) == value]**2)/8
            rows = basis[flags == value]
            stay += p*(rows.T @ rows)
            assert s.hop.swap_term(value, value).flux == 0
        mask = flags == 5
        v = basis[mask].T @ blank[mask]
        transfer = np.outer(v, v)
        assert abs(s.hop.swap_term(5, 0).flux) == 3
        assert s.hop.swap_term(5, 0).flux == -s.hop.swap_term(0, 5).flux
        a, b = q[:, j], q[:, 1-j]
        np.testing.assert_allclose(stay @ a, d*a, atol=1e-12, rtol=0)
        np.testing.assert_allclose(stay @ b, e*b, atol=1e-12, rtol=0)
        np.testing.assert_allclose(transfer, w*np.outer(a, a), atol=1e-12, rtol=0)
        full.append(np.block([[stay, transfer], [transfer, stay]]))

    # Power the full two-site eight-column product before reducing to the qubit.
    lift = np.kron(np.eye(2), q)
    n, t = 4096, 123
    x = t/(4*n)
    u, v = [cos(x)*np.eye(8)+1j*sin(x)*swap for swap in full]
    even, odd = s.step(t, n)
    target = np.kron(((even+odd)*np.eye(2)+(even-odd)*s.rail.X)/2, np.eye(2))
    for block in (u@v, v@u):
        result = np.linalg.matrix_power(block, n) @ lift
        np.testing.assert_allclose(result, lift @ target, atol=1e-11, rtol=0)


def test_all_pulses_and_unconditional_outcomes():
    _, _, d, e, w = s.opening()
    for t in (32, 64, 400):
        with mp.workdps(55):
            x = mp.mpf(t)/(4*s.PAIRS)
            direct = [complex(((mp.cos(x)+1j*mp.sin(x)*v)*(mp.cos(x)+1j*mp.sin(x)*e))**s.PAIRS)
                      for v in (d+w, d-w)]
        even, odd = s.step(t)
        np.testing.assert_allclose([even, odd], direct, atol=1e-12, rtol=0)
        expected = np.exp(1j*t*(d+e+np.array([w, -w]))/4)
        assert np.max(np.abs([even, odd]-expected)) < s.loss(t)
        m = ((even+odd)*np.eye(2)+(even-odd)*s.rail.X)/2
        for sign, tag in ((1, "plus"), (-1, "minus")):
            out = m @ np.array([1, (sqrt(3)+1j*sign)/2])/sqrt(2)
            a, b = abs(out)**2
            np.testing.assert_allclose(s.output(t, tag), [b, a, 1-a-b], atol=1e-13)
        y = np.array([1, 1j])/sqrt(2)
        assert abs(abs(np.vdot(y, m[:, 0]))**2-s.output(t, "phase")[0]) < 1e-13
        assert abs(abs(m[1, 0])**2-s.output(t, "arrive")[0]) < 1e-13
        assert abs(s.output(t, "phase")[0]-(1+sin(w*t/2))/2) < 2*s.loss(t)
