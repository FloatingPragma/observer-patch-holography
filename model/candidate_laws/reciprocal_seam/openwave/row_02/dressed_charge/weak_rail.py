"""An unmeasured input on two ports and an energy and spin comparison on its arrival."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from math import log, sin, sqrt, pi
from pathlib import Path

import numpy as np

from . import weak_colour as c

OUT = Path(__file__).with_suffix(".json")
PORTS = (0, 9)
RELAY = ((688, 691), (664, 688), (688, 691))
SEED = 79044661258232
TRIALS = 2**34
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
AXES = ((Z+X)/sqrt(2), (Z-X)/sqrt(2), -1j*Z@X)


def routes(name):
    """Both alternatives use exactly the same nineteen external bookings."""
    q = c.relay.q
    links, owners, d, faces, _ = q.cut.chart()
    base = q.sharp(json.loads(q.OUT.read_bytes())["owners"])
    prepared, _ = q.prepare(base, links, *map(int, name))
    park = tuple(links.index(tuple(e)) for e in json.loads(c.relay.OUT.read_bytes())["park"])
    idle, finish, _ = q.cut.source.stroke(prepared, links, park)
    forward, start, _ = q.stroke(finish, links, q.MOVES)
    assert not any(idle) and start[691] == 5 and start[664] == 0
    assert forward == d.T*c.sp.Matrix([q.POTENTIAL.get(i, 0) for i in owners])
    assert not any(faces.T*forward)
    for left, right in ((5, 0), (0, 5)):
        primary, out, tags = q.stroke({**start, 691: left}, links, q.MOVES[::-1])
        secondary, end, extra = q.stroke({**out, 664: 0, 691: right}, links, RELAY)
        assert out == {**finish, 664: left}
        assert end == {**out, 664: right, 691: 0}
        assert tags[664] == extra[664] == 691 and extra[691] == 664
        assert extra[688] == 688 and out[691] == 1
        assert primary+secondary == -forward
    return -forward


def preparation():
    """Both holes before delivery. Restore D-uniformity only after delivery."""
    adjacency = c.angular.w.ob.marker.geometry()[0]
    _, u = np.linalg.eigh(adjacency)
    slow = u[:, 8:11] @ u[:, 8:11].T
    frame = np.column_stack([np.ones(12), slow[:, PORTS]])
    wedge = np.linalg.det(frame[c.TRIPLES])
    wedge /= np.linalg.norm(wedge)
    clear = ~np.isin(c.TRIPLES, PORTS).any(axis=1)
    available = float(np.sum(wedge[clear]**2)*7/9)
    amplitudes = np.repeat(wedge*clear, 9)[:, None]*(c.WORDS[:, 3, None] == PORTS)*7/sqrt(72)
    np.testing.assert_allclose(amplitudes.T @ amplitudes, np.eye(2)*available*7/8, atol=1e-14)
    return available, amplitudes


@cache
def spin():
    """Signs of lower-only currents after coherent amplification of the probe arms."""
    b = c.line_basis(1)
    marking = (c.WORDS[:, 3, None] == np.arange(12)).astype(float)
    op = c.signed_probe(b, marking)
    a = np.linalg.norm(op, axis=(1, 2))/2
    assert min(a) > sin(pi/402)
    x, y, _, fast = 1j*op/a[:, None, None]
    for h in (x, y, fast):
        np.testing.assert_allclose(h.conj().T, h, atol=1e-11, rtol=0)
        np.testing.assert_allclose(h@h, np.eye(4), atol=1e-11, rtol=0)
    np.testing.assert_allclose(x@y, -y@x, atol=1e-11, rtol=0)
    for h in (x, y):
        np.testing.assert_allclose(h@fast, fast@h, atol=1e-11, rtol=0)
    return fast@x, fast@y


@cache
def channel():
    available, incoming = preparation()
    m = c.line_basis(1).T @ incoming
    z, x = spin()
    gram = m.T @ m
    e, q = np.linalg.eigh(gram)
    assert e[0] > .01
    # A supplied attenuation at R before delivery, counted including its refusal.
    filter_r = (q*np.sqrt(e[0]/e)) @ q.T
    result = m @ filter_r
    np.testing.assert_allclose(result.T @ result, np.eye(2)*e[0], atol=1e-14, rtol=0)
    for output, target in ((z, Z), (x, X)):
        np.testing.assert_allclose(output @ result, result @ target, atol=1e-11, rtol=0)
    return available, m, filter_r


def joint(marked):
    """Rows are R settings, columns A settings, then R and A signs (+ then −)."""
    _, m, _ = channel()
    signs = np.array([1, -1])[:, None, None]
    data = np.empty((3, 2, 2, 2))
    for j, a in enumerate(AXES):
        if marked:
            a = np.diag(a.diagonal())
        for k, b in enumerate(spin()):
            r = (np.eye(2) + signs*a)/2
            t = (np.eye(4) + signs*b)/2
            data[j, k] = np.einsum("aij,bij->ab", r, m.T @ t @ m).real / np.sum(m*m)
    np.testing.assert_allclose(data.sum(axis=(2, 3)), 1, atol=1e-13, rtol=0)
    assert data.min() >= 0
    return data


def correlations(rng, n, marked):
    # All accepted pairs receive settings. No probe sign can be discarded.
    # Fix the sampling grid across BLAS versions. Include its error in each mean.
    draws = rng.multinomial(n, np.round(joint(marked)/6, 12).ravel()).reshape(3, 2, 2, 2)
    totals = draws.sum(axis=(2, 3))
    assert np.all(totals > 0) and totals.sum() == n
    mean = 2*np.trace(draws, axis1=2, axis2=3)[:2]/totals[:2]-1
    score = mean.sum()-2*mean[1, 1]
    error = np.sqrt(2*log(128/.01)/totals[:2]).sum()+4e-10
    return dict(pairs=draws.tolist(), score=bracket(score, error))


def least_rate(pairs, lower):
    """Bound the smaller eigenvalue using only R's three accepted sign totals."""
    rows = np.asarray(pairs).sum(axis=(1, 3))
    n = rows.sum(axis=1)
    mean = 2*rows[:, 0]/n-1
    limit = np.linalg.norm(np.abs(mean)+np.sqrt(2*log(128/.01)/n)+1e-10)
    return float(np.floor(1e8*lower*max(0., 1-limit))/1e8)


def bracket(value, error):
    return [int(np.floor((value-error)*1e8))/1e8, int(np.ceil((value+error)*1e8))/1e8]


def bank(rng, work, marked, reference, width):
    available, m, _ = channel()
    probability = float(np.sum(m*m)/2)
    refused, other, accepted = map(int, rng.multinomial(
        TRIALS, [1-available, available-probability, probability]))
    phase = (round(float(c.detector()[0][1]), 11)-(5-sqrt(5)))*c.survey.STEP + float(work)/3
    bins = rng.multinomial(accepted, c.pointer(phase))
    centre, (lo, hi), _ = c.survey.peak(bins, accepted, single=True)
    price = [(lo-reference[1])/width[1], (hi-reference[0])/width[0]]
    rate = bracket(accepted/TRIALS, sqrt(log(128/.01)/(2*TRIALS)))
    signs = correlations(rng, accepted, marked)
    if not marked:
        signs["least_rate_lower"] = least_rate(signs["pairs"], rate[0])
    return dict(work=str(work), marked=marked, unavailable=refused, other=other,
                arrivals=accepted, rate=rate, bin=centre, height=int(bins[centre]),
                price=[int(np.floor(price[0]*1e8))/1e8, int(np.ceil(price[1]*1e8))/1e8], **signs)


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    source = c.delivery()
    rng = np.random.default_rng(SEED)
    zero, a = c.standard(rng, 0)
    dimer, b = c.standard(rng, c.survey.STEP)
    width = b[0]-a[1], b[1]-a[0]
    settings = {}
    for name in ("00", "11"):
        routes(name)
        work = Fraction(source["work"][name])
        ref, interval = c.standard(rng, float(work)/3)
        settings[name] = dict(reference=ref, banks=[
            bank(rng, work, marked, interval, width) for marked in (False, True)])
    _, m, _ = channel()
    return dict(source=source, price_scan_sha256=sha256(c.OUT.read_bytes()).hexdigest(),
                seed=SEED, trials=TRIALS, zero=zero, dimer=dimer, settings=settings,
                channel_extrema=np.linalg.eigvalsh(m.T @ m).round(10).tolist(),
                scope="Recovery of an input qubit on a supplied receiver and a resolved line.",
                electron_mass=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
