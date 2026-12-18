"""Check the hypotheses on the actual wiring, and try to overturn the ordering."""

from itertools import product
from math import hypot

import numpy as np
import pytest

from ....reciprocal_seam_v6.geometry import load_sphere
from ..law import Law, hopping
from .__main__ import BRANCHES, ERROR, calculate
from .contact import panel, physical
from .law import ANGLE, ORDER, Gauge, certificate, charges, no_short_cycles


def test_branches_and_domain():
    assert charges("centre") == (2, 2, 2, -3, -3)
    assert charges("global") == (0,)*5
    assert charges("electric") == (-1, -1, -1, 3, 0)
    with pytest.raises(ValueError):
        Gauge(kappa=-1)
    with pytest.raises(ValueError):
        Gauge(beta=float("nan"))
    with pytest.raises(ValueError):
        Gauge("unregistered")
    with pytest.raises(ValueError):
        no_short_cycles({"n": 4, "ei": [0, 1, 2, 0], "ej": [1, 2, 3, 3]})
    with pytest.raises(ValueError):
        certificate(load_sphere(1), Law(cost=60))
    with pytest.raises(ValueError):
        certificate(load_sphere(1), Law(contact=0))


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_spheres(level):
    row = calculate(level)
    cert = row["selection"]
    assert cert.magnitude == 2 and cert.other_profiles > 8.29
    assert min(cert.margins.values()) > 2.29
    for name, mass in [("colour", 8), ("weak", 12)]:
        sector = cert.sectors[name]
        assert sector.gap.low == mass < sector.best_upper <= sector.gap.high < sector.other_floor
        band = row["transfer_recovered_envelope"][name]
        assert mass-.002 < band.low < mass < band.high < mass+.002
        for sign in row["tilt_recovered_envelope"][name]:
            assert mass-.17 < sign.low < mass < sign.high < mass+.17
    assert row["twist_radius_below"] > ERROR
    assert all(v.success_floor > .62 and v.amplitude_error < .45
               for v in row["neutral_pulses"].values())


@pytest.mark.parametrize("branch", BRANCHES)
def test_twisted_transport_and_corner_cost(branch):
    g = load_sphere(1)
    rng = np.random.default_rng(515)
    a = rng.integers(ORDER, size=len(g["ei"]))
    theta = rng.integers(ORDER, size=g["n"])
    rotated = a + theta[g["ej"]] - theta[g["ei"]]
    gauge = Gauge(branch)
    assert gauge.face_cost(g, a) == pytest.approx(gauge.face_cost(g, rotated))
    one = np.zeros_like(a)
    one[0] = 1
    assert gauge.face_cost(g, one) == pytest.approx(2*(1-np.cos(ANGLE)))
    bare = hopping(g)
    for i, p in enumerate(charges(branch)):
        t = gauge.transport(g, i, a)
        u = np.exp(1j*ANGLE*p*theta.repeat(2))
        want = t.multiply(u[:, None]).multiply(u.conj())
        assert abs(want - gauge.transport(g, i, rotated)).max() < 1e-12
        if p:
            assert abs(t - bare).max() > .1
        else:
            assert abs(t - bare).max() < 1e-12
        assert abs(abs(t @ t) - abs(bare @ bare)).max() < 1e-12
        flip = np.arange(len(u)) ^ 1
        assert abs(t.conj()[flip][:, flip] + gauge.transport(g, i, -a)).max() < 1e-12


def test_compare_every_signed_profile_on_a_contact():
    # Keep one spin and one component. Compare just the fermion and field
    # energy against uniform +2, without using the counter or wall price.
    t = panel(hopping(load_sphere(1)), [0, 16], 1)
    v = float((t@t).diagonal().real.max())
    for kappa in (0., 1., 40.):
        def minimum(q):
            pair = physical(t, 2, 3, 4*np.array(q), Gauge(kappa=kappa))
            return min(pair.levels(k)[0] for k in range(5))

        ref = minimum([2, 2])
        for q in product(range(-3, 4), repeat=2):
            floor = sum(hypot(8, np.sqrt(v))-hypot(4*z, np.sqrt(v)) if abs(z) < 2
                        else -4*(abs(z)-2) for z in q)
            assert minimum(q) >= ref + floor - 1e-11
