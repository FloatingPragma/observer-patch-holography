"""Audit Spindle return timing with the independent link and meter calculations."""
import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from ..chime import ports
from ..unison_loom import balance, connection, reader
from . import charged_flight as cf, clock, launch, launch_return as ret, return_redshift as red


def launch_gate(m, phase):
    w, basis = np.linalg.eigh(ports.H[m.port])
    return (basis*np.exp(1j*phase[:, None]*w)[:, None]) @ connection.adj(basis)


def predicted(mesh, initial, flux, s, depth=None, change=None, delay=False):
    """Evolve independently with block spectral exponentiation and a changed circulation."""
    u, e = initial, np.zeros_like(initial)
    rates, at_home = [], []
    for k, row in enumerate(flux):
        loops, grad = mesh.evaluate(u)
        rate = connection.channels(loops)
        rates.append(rate)
        if depth is not None and (k == depth or (delay and k == depth+1)):
            # Apply the change as a divergence-free central current.
            row = row+change if k == depth else row-change
        u, e = mesh.step(u, e, row, grad)
        at_home.append(np.r_[rate[s.corners].ravel(), connection.central(e[s.edges])])
    return np.stack(rates), np.stack(at_home)


@pytest.mark.parametrize("key", cf.bookings())
def test_front(key):
    info, tape, signs = cf.delivery(key)
    diff = tape["lo"][0]-tape["hi"][0]
    choice = max(launch.first(info, diff), key=lambda x:x["score"])
    m, flux, start, branch = ret.inputs(info, diff, choice)
    mesh = connection.Mesh(info)
    s = ret.station(info, m, choice)
    D, _, f, _, _, _, o, c, _, B = balance.observations(info, tape, signs)
    assert np.array_equal(f[:len(flux)], flux)
    # Graph distances from corner incidence, ignoring both layer calculations.
    dist = shortest_path((abs(B).T @ abs(B)) > 0, directed=False, unweighted=True)
    assert np.array_equal(s.reach, dist[s.corners].min(axis=0))
    support = np.flatnonzero(abs(B[choice["edges"]]).sum(axis=0))
    assert np.array_equal(s.depth, dist[support].min(axis=0))
    assert (m.pair[s.edges] == s.home).any(axis=1).all()
    phase = diff/np.sqrt(12)
    initial = launch_gate(m, phase)
    phase[choice["edges"]] = choice["alternatives"][1-branch]
    alt = launch_gate(m, phase)
    rates, nominal = predicted(mesh, initial, flux, s)
    other, _ = predicted(mesh, alt, flux[:5], s)
    ref, prefix = ret.forward(m, flux, start[branch], s, 4)
    _, rival = ret.forward(m, flux[:5], start[1-branch], s, 4)
    assert abs(ref-nominal).max() < 2.e-6
    # Match the raw combinations through the other loop and field implementation.
    for d in range(1, 5):
        if 2*d >= len(flux):
            continue
        relays = (s.depth == d) & (s.reach == d)
        assert np.any(relays)
        phase_diff = rates[d]-other[d]
        central = phase_diff @ np.array([0., .4, 0., -.6])
        change = B @ (central*relays)/2
        assert np.linalg.norm(change) > 1.e-6
        assert abs(D @ change).max() < 1.e-13
        assert abs(change[s.edges]).max() == 0
        for delay in (False, True):
            control = ret.predict(m, flux, s, prefix, rival, d, delay)
            _, spectral = predicted(mesh, initial, flux, s, d, change, delay)
            assert abs(control-spectral[d:]).max() < 2.e-6
            assert abs(spectral[:2*d]-nominal[:2*d]).max() < 1.e-12
            assert abs(spectral[2*d, :12]-nominal[2*d, :12]).max() > 1.e-9
            got = ret.compare(s, tape, ref[d:], control, d)
            assert got["first_loop_gap"] > 1.e-9
            # Rebuild the likelihood on unpaired meter columns with a common clock.
            t = len(flux)
            y = np.column_stack((tape["rate"][:t, s.corners].reshape(t, -1), c[:t, s.edges]))
            def residual(mu):
                return np.sum((mu-y)**2)+np.sum((mu[:-1, 12:]-o[1:t, s.edges])**2)
            assert abs(got["gain"]-(residual(spectral)-residual(nominal))/6) < 1.e-4
    bad = ref[1:].copy()
    bad[0, 0] += .01
    with pytest.raises(ArithmeticError, match="before"):
        ret.compare(s, tape, ref[1:], bad, 1)


def test_timing():
    results = ret.report()["pooled"]
    for d, wait, miss in [(1, 144.18, 103.82), (2, 63.40, 91.48),
                          (3, 32.10, 56.40), (4, -1.07, .02)]:
        row = results[d]
        assert abs(row["delay"]["gain"]-wait) < .01
        assert abs(row["omit"]["gain"]-miss) < .01
        assert row["delay"]["expected_first"] < .002
        assert row["delay"]["early"] < 2.
        assert row["delay"]["first"] == pytest.approx(row["omit"]["first"], abs=1.e-9)
        assert row["delay"]["gain"] == pytest.approx(sum(
            row["delay"][name]["gain"] for name in ("loops", "closing", "opening")))


def test_rate_enclosure():
    sample = red.sample("L2-7093")
    rows, _, depth = sample
    lo, hi = red.envelope(rows, 64)
    nominal = abs(clock.amplitude(rows, clock.LOW, clock.LOW*clock.RHO))**2
    # Flip every sign. The reconstructed probabilities are independent of them.
    flipped = rows.copy()
    flipped["plus"] = ~rows["plus"]
    for f in red.FRACTIONS:
        eps = red.bets(rows, depth, [f], count=64)[0]
        inv = red.bets(flipped, depth, [f], count=64)[0]
        plus, minus = [np.exp(np.where(rows["plus"], a[0], b[0]))
                       for a, b in ((eps, inv), (inv, eps))]
        assert np.allclose(np.maximum(plus, minus), np.exp(eps[1]))
        top = .663*np.log(3)/(2*np.pi*f*depth)
        for k, angle in enumerate(np.linspace(0, clock.LOW, 129)):
            p = abs(clock.amplitude(rows, angle, angle*clock.RHO))**2
            j = min(k//2, 63)
            assert np.all((lo[:, j] <= p) & (p <= hi[:, j]))
            eligible = angle <= top
            assert max((p*plus+(1-p)*minus)[eligible], default=0.) <= 1.+1.e-10
        assert np.all(plus[top >= clock.LOW] == 1.)
        assert np.all(minus[top >= clock.LOW] == 1.)
        assert np.all(nominal*plus+(1-nominal)*minus >= 1.-1.e-12)


def test_angles_and_exceptions():
    table = red.report()
    assert table["threshold"] > np.log(1000)
    panels = table["panels"]
    assert panels["all"]["count"] == 3524
    assert panels["all"]["exceptions"] == [149, 125, 73, 41, 21, 12]
    assert panels["charged"]["count"] == 1268
    assert panels["charged"]["exceptions"] == [43, 34, 17, 8, 1, 0]
    assert panels["fresh_charged"]["exceptions"][0] == 24
    assert panels["still"]["count"] == 106
    for p in panels.values():
        assert p["gain"][0] > table["threshold"]
    # Independent sweep over unequal periods and extra clock revolutions.
    angle = np.geomspace(.0001, 1.e9, 10000)
    for d in (1, 2, 3):
        for f in red.FRACTIONS:
            a = 2*np.pi*d*f/np.log(3)
            z = np.exp(-a*angle)
            assert np.all(2*z*angle/(1+z*z) <= .663/a)


def test_partial_clock_response():
    # Bound over all angles by x exp(-x/n), and check the numerical constants.
    assert 1073**10 > 2*1000**10
    for n, denominator in ((10, 6), (16, 10)):
        assert n*1073*10 < 663*denominator*27
        x = np.linspace(0., 300., 20001)
        assert np.max(x/np.cosh(x)**(1/n)) < .663*denominator
    panel = red.sample("L1-6092")
    lapse = 1/np.cosh(2*np.pi*clock.LOW*panel.depth/np.log(3))
    assert np.all(clock.LOW*lapse**0 == clock.LOW)


def test_delay_escape():
    # A shorter light interval with positive waiting permits a common rate
    # at every selected relay. This control covers only the clock readings.
    theta = clock.LOW+.001
    k = 2*np.pi*theta/np.log(3)
    for d in (1, 2, 3):
        light_fraction = np.arccosh(theta/clock.LOW)/(k*d)
        assert 0. < light_fraction < .1
        assert abs(theta/np.cosh(k*d*light_fraction)-clock.LOW) < 1.e-14
