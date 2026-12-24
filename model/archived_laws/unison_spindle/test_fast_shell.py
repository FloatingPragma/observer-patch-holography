"""Cross-check the static diameter and all appointments in the scheduled counterexample."""
from math import acosh, log, pi, sqrt

from flint import arb, ctx
import numpy as np
import pytest

from . import charged_flight as cf, fast_shell as fs, winding


@pytest.fixture(scope="module")
def report():
    return fs.report()


def test_echo(report):
    assert report["squared"] == 6339840
    assert abs(report["pooled"]-.9859025) < 1.e-6
    assert len(report["histories"]) == 8
    # Independent hyperboloid distance from one endpoint to the antipode.
    for n in (1, 21, 55):
        k = 4*pi*pi*n/log(3)
        p = .07716 if n < 55 else 1/9
        r = sqrt(3*sqrt(3)*320/(16*pi))*sqrt(2/(9*p))
        direct = 2*acosh(1+2*(k*r)**2)/k
        with ctx.workprec(160):
            assert abs(float(fs.diameter(arb(p), n))-direct) < 1.e-12


@pytest.mark.parametrize("key", list(cf.bookings()))
def test_excursions(key, report):
    info, _, signs = cf.delivery(key)
    legs, depth = winding.plan(info)
    model = winding.itinerary(len(legs), legs, depth, fs.N)
    with ctx.workprec(192):
        rho = (3+arb(5).sqrt())/2
        x = arb.pi()/6+2*arb.pi()*fs.M
        k = 2*arb.pi()*x/arb(3).log()
        z = k*(len(legs)*6*arb(3).sqrt()/(16*arb.pi())).sqrt()
        lapse = 1/(1+z*z).sqrt()
        correction = arb(2*fs.B)*arb.pi()/x
        assert abs(float(correction)-fs.budget(len(legs), model)) < 1.e-12
        for label, item in model["profiles"].items():
            i, j = map(int, label.split("-"))
            f = arb(j-i)/20
            trip = f*2*correction
            # At the slower end of the bracket enough stationary time
            # remains to run the entire excursion at fixed shell radius.
            v = 1-arb(item["one_minus_speed"])*arb("1.000001")
            assert 0 < trip < f-2*z.asinh()/(v*k)
            lost = trip*(1-(1-arb(3)/4).sqrt())
            assert abs(lost*x/(2*arb.pi())-(j-i)*(fs.B//20)) < arb("1e-30")
            if i == 0:
                assert trip*arb(3).sqrt()/4 > arb(5)/100
        assert 0 < abs(rho*fs.B-20*winding.fibonacci(54)) < arb("2.72e-10")
        assert k*lapse > 0
    # Count active exposure gaps directly at each delivery address.
    gaps = np.concatenate([np.diff([0, *(np.flatnonzero(bits)+1), len(bits)]) for bits in signs.T])
    assert gaps@gaps == report["histories"][key]["squared"]
