"""Check the detectors directly, without the compressed spin kernels."""

from dataclasses import replace
from math import pi

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from .....reciprocal_seam_v6.geometry import load_sphere
from ...law import Law, hopping
from ...selection import transport_bounds
from .alignment import NODES, compatible
from .emitter import links
from .invert import durations, flight_tick, outward
from .reader import Band, Record, Sweep, advance, local_advance, overlap, ratio, stencil
from .trial import Schedule, compare, emit, wiring


def includes(band, value):
    assert band.low <= value <= band.high


@pytest.mark.parametrize("sign", [1, -1])
def test_spin_and_parity_detectors_on_the_full_generator(sign):
    t = hopping(load_sphere(1))
    b = transport_bounds(t).norm_squared
    n = t.shape[0]
    h = Law().matter(t, "weak", [2*sign]*(n//2))
    delays = np.array([.52, 2.45, 7.84])
    # Launch both spins in each Z parity. Project on the two Y axes at readout.
    start = np.eye(2*n, dtype=complex)[:, [0, 1, n, n+1]]
    for y, k in links(t, b, 0, [0, 16, 12]).items():
        measured, derivative = k.counts(sign*12, delays)
        for j, delay in enumerate(delays):
            u = expm_multiply(-1j*delay*h, start)
            p, q = (a[2*y:2*y+2] for a in np.split(u, 2))
            y_difference = (abs(p-1j*q)**2-abs(p+1j*q)**2)/2
            s = (y_difference[:, 2:].sum()-y_difference[:, :2].sum())/4
            d = (np.sum(abs(p[:, 2:])**2)+np.sum(abs(q[:, :2])**2))/4
            total = np.sum(abs(p)**2+abs(q)**2)/4
            np.testing.assert_allclose(measured[j], (d, s, total), atol=1e-12, rtol=0)
            assert abs(derivative[j, 0]-sign*12*s) < 1e-11
        trial = k.sweep(sign*12, 7.84, .011)
        includes(advance(trial, 1e-11), sign*.132)


def test_one_clock_change_and_the_failure_of_a_global_unit():
    t = hopping(load_sphere(1))
    routes = wiring(load_sphere(1), t)
    h, k, v = Schedule().ticks
    settings = Schedule(ticks=(h, k*.8, v))
    mass = {"colour": 8., "weak": 12.}
    reports = emit(routes, mass, settings)
    unit = outward(t, 0)
    out = compare(reports, unit, 2e-10)
    includes(out["first"], .8*k/h)
    assert out["first"].high < 1 < k/h
    includes(out["via_middle"], v/h)
    assert out["via_middle"].high < 1
    # Change just the last comparison. The prediction uses the first two.
    bad = emit(routes, mass, Schedule(ticks=(h, k*.8, v*.95)))
    inconsistent = reports.crossings[:2] + bad.crossings[2:]
    with pytest.raises(ValueError, match="Incompatible"):
        compare(replace(reports, crossings=inconsistent), unit, 2e-10)
    # An overall change of generator units and inverse change of every delay
    # preserves every pilot record. The unit comes from the contact calibration.
    f = 1.1
    scaled = Schedule(tuple(tick/f for tick in settings.ticks),
                      tuple(dt/f for dt in settings.delays))
    same = emit(wiring(load_sphere(1), f*t), {k: m*f for k, m in mass.items()}, scaled)
    np.testing.assert_allclose(same.departures, reports.departures, atol=1e-12, rtol=0)
    for x, y in zip(reports.crossings, same.crossings, strict=True):
        for a, b in ((x.launch, y.launch), (x.read, y.read)):
            np.testing.assert_allclose([*vars(a.centre).values(), *a.earlier, *a.later],
                                       [*vars(b.centre).values(), *b.earlier, *b.later],
                                       atol=1e-12, rtol=0)
    other = compare(same, outward(f*t, 0), 2e-10)
    includes(other["ticks"][0], h/f)
    assert other["ticks"][0].high < out["ticks"][0].low


def test_repeated_readings_retain_aliases_or_exclude_the_whole_model():
    # No hopping, so every half period gives the same on-site readings.
    k = links(csr_matrix((2, 2)), 1., 0, [0])[0]
    trial = k.sweep(12, .48, .009)
    domain = Band(.4, 1.3)
    aliases = durations(k, Band(12, 12), trial.centre, 1e-10, domain)
    assert len(aliases) == 4
    for i, dt in enumerate(aliases):
        includes(dt, .48+i*pi/12)
    impossible = replace(trial.centre, total=.92)
    assert durations(k, Band(12, 12), impossible, 1e-10, domain) == ()
    uninformative = Record(.5, 0., .5)
    assert durations(k, Band(12, 12), uninformative, 1, domain) == (domain,)
    # Unit radius about a nonzero signed quadrature can still exclude one sign.
    assert len(durations(k, Band(12, 12), impossible, 1, domain)) > 1


def test_alignment_boundary_phases_and_count_errors():
    constant = np.full(30, .1)
    assert compatible(constant, constant, 0) == (Band(0, 1),)
    assert compatible(constant, 1-constant, 1e-4) == ()
    rng = np.random.default_rng(855)
    for phase in (.03, .17, .499999):
        for r in (.19, .74, 1.):
            def batch(scale):
                clean = .5+.48*np.cos(phase*scale*NODES+.67)
                return clean + rng.choice([-1e-4, 1e-4], len(clean))
            found = compatible(batch(1), batch(r), 1e-4)
            assert any(interval.low <= r <= interval.high for interval in found)


def test_stencil_tail_and_unresolved_instruments():
    for order in (1, 4, 8, 15, 23):
        w, r = stencil(order, .5)
        for phase in np.linspace(-.5, .5, 37):
            value = 2*np.dot(w, np.sin(phase*np.arange(1, 2*order, 2)))
            assert abs(value-phase) <= r/2+1e-14
    empty = Sweep(Record(0., 0., 1.), (.1,), (.1,))
    with pytest.raises(ValueError, match="quadrature"):
        advance(empty, 0)
    with pytest.raises(ValueError):
        advance(replace(empty, later=()), 0)
    with pytest.raises(ValueError):
        flight_tick([1.]*15, 1e-5, 1.)
    with pytest.raises(ValueError):
        flight_tick([.9]*15, 1e-10, 0.)
    with pytest.raises(ValueError):
        local_advance([.9, 1.1], 0.)
    includes(local_advance([np.sin(-.2*j) for j in range(1, 30, 2)], 1e-11), -.1)
    with pytest.raises(ValueError):
        ratio(Band(-1, 1), Band(1, 2))
    with pytest.raises(ValueError):
        overlap(Band(1, 2), Band(3, 4))
    with pytest.raises(ValueError):
        Schedule(ticks=(.013, .008, .007))
    with pytest.raises(ValueError):
        links(csr_matrix((2, 2)), 1., 0, [0], samples=32)[0].counts(12, [.5])
