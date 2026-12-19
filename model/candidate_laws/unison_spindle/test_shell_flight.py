"""Audit free flights with full five-component propagation and interval arithmetic."""
from fractions import Fraction
from itertools import product

from flint import arb, ctx
import numpy as np
import pytest

from . import charged_flight as cf, clock, phase_support as support
from . import shell_flight as flight, shifted_flight as shifted, test_coast, winding


@pytest.fixture(scope="module")
def panels():
    return {k: flight.read(k) for k in flight.KEYS}


@pytest.mark.parametrize("key", flight.KEYS)
def test_direct(key, panels):
    panel = panels[key]
    p, signs, count, bands = flight.select([panel], "all")
    info, tape, observed = cf.delivery(key)
    legs, _ = winding.plan(info)
    settings = [(0.136, .043), (.831, 2.814)]
    duration = np.array([(np.diff(legs)*x+y)/clock.LOW for x, y in settings]
                        + [np.tile([1., 0., 0., 0.], (len(legs), 1))])
    shape = len(duration), min(len(observed), cf.STOP), len(legs), 4
    direct = test_coast.direct(info, tape, observed, np.broadcast_to(duration[:, None], shape))
    t = panel.tracks
    address = (t["write"]-1, t["end"])
    assert np.array_equal(observed[address] > 0, signs)
    expected = direct[:, *address, 0]
    assert np.max(abs(p-expected[-1])) < 1.e-7
    assert np.array_equal(np.sort(np.concatenate([g.rows for g in bands])), np.arange(len(t)))
    for (x, y), target in zip(settings, expected[:-1], strict=True):
        phase = clock.RHO*(20*t["age"]*x+count*y)
        for g in bands:
            assert np.ptp(phase[g.rows]) == 0
            assert np.max(abs(g.probability(x, y, phase[g.rows[0]])-target[g.rows])) < 1.e-7


def test_sign_selection(panels, monkeypatch):
    key = "L2-7093"
    info, tape, signs = cf.delivery(key)
    monkeypatch.setattr(cf, "delivery", lambda _: (info, tape, -signs))
    flipped = flight.read(key)
    a = panels[key]
    assert np.array_equal(a.nominal, flipped.nominal)
    assert np.array_equal(a.tracks, flipped.tracks)
    assert np.all(a.signs != flipped.signs)
    for u, v in zip(a.paths, flipped.paths, strict=True):
        for (i, g), (j, h) in zip(u, v, strict=True):
            assert i == j and np.array_equal(g, h)


def test_weighted_support(panels):
    p, _, _, bands = flight.select([panels["L2-9093"]], "charged")
    q = support.comparison(bands, p, steps=3)
    w = (p-q)/(q*(1-q))
    poly = support.polynomial(bands, w)
    nx, ny = 256, 64
    tab = support.grid(poly, nx, ny)
    peak, err = support.upper(poly, nx, ny)
    with pytest.raises(ValueError):
        support.grid(poly, 12, 8)
    for i, j in [(0, 0), (5, 23), (210, 47), (8.2, .4), (129.5, 63.8)]:
        x, y = 2*np.pi*i/nx, 2*np.pi*j/ny
        total = 0.
        for g in bands:
            # Infer the independent maximum from three phase probes.
            r, s, t = [w[g.rows] @ g.probability(x, y, phase) for phase in (0., np.pi, np.pi/2)]
            centre = (r+s)/2
            total += centre+np.hypot(r-centre, t-centre)
        if isinstance(i, int):
            assert abs(tab[i, j]-total) < 1.e-9
        assert total <= peak+err
    z = support.competitor(bands, w)
    mean = z*p/q+(1-z)*(1-p)/(1-q)
    assert np.max(abs(mean-1-w*(z-q))) < 1.e-10
    assert np.log(mean).sum() < peak+err-w @ q


def test_pooled(panels):
    for k in panels:
        assert flight.calibration(k)["chord"] > .16
    for name, count, lower in (("all", 5282, 12), ("charged", 2694, 8)):
        result = flight.measure(list(panels.values()), name)
        assert result["signs"] == count and result["groups"] == 26
        assert result["interpolation"] > 0 and result["score"] > lower
        assert result["score"]-(.001-flight.ERROR)*result["price"] > np.log(100)


def test_geometry():
    result = flight.bounds()
    assert result["error"] < flight.ERROR
    with ctx.workprec(256):
        c = arb(3).log()/(2*arb.pi())
        for rate, a, slots, cosine in product((750, 751, 2000), (3, 12), (1, 7, 18), (-1, 0, 1)):
            k = arb(rate)
            h = (1+(a*k)**2).sqrt()
            # Hyperboloid product of stationary endpoints, without the asymptotic formula.
            z = ((k*slots/20).cosh()+(a*k)**2*cosine)/(h*h)
            assert z > 1
            delta = c*h*(z.acosh()-k*slots/20+2*h.log())
            assert abs(delta) < arb(flight.ERROR)
        assert 23*(1+arb("0.5")*(750*3)**2/10000).acosh()/750 > arb(19)/100


def test_two_flights():
    result = shifted.report()
    assert (result["periods"], result["delivery"], result["signs"]) == (120480, 32720, 11763)
    assert result["remainder"] < 1.e-28
    d = shifted.DEN
    times = [Fraction(0)] + [Fraction(1, d)+(1-Fraction(1, d))*j/20 for j in range(3, 18)]
    times.append(Fraction(1))
    u = Fraction(1, 12)
    for scale, row in result["examples"].items():
        for i, start in enumerate(times[:-1]):
            for end in times[i+1:]:
                f = end-start
                assert f > Fraction(49, 1000)
                assert ((row["m"]+u)*f) % 1 == (u if i == 0 else 0)
                assert shifted.TURNS*f % 1 == 0
        # Reconstruct the physical radius from the integers alone.
        with ctx.workprec(1024):
            x = arb.pi()/6
            rho = (3+arb(5).sqrt())/2
            rate = x*(12*shifted.TURNS+1)
            k = rate*2*arb.pi()/arb(3).log()
            h = x*(12*row["m"]+1)/rate
            a = (h*h-1).sqrt()/k
            assert abs(a-(scale*6*arb(3).sqrt()/(16*arb.pi())).sqrt()) < arb("1e-32")
            offset = 2*h*rate*h.log()/k
            for angle in (rate-x, h*rate-x, offset):
                for v in (1, rho):
                    assert abs((angle*v/2).sin()) < arb("5e-19")
            assert h-16*offset/rate-1 > arb("1e60")
            assert 2*(k*a).asinh() < k/1000
            assert abs(((rate-x)*rho/2).sin()) < arb("2e-53")
            # Worst case for the presence bound, at the smallest allowed
            # static duration and the largest allowed shell radius.
            assert 12*(1+24000**2)*arb(-200).exp() < arb(1)/4
