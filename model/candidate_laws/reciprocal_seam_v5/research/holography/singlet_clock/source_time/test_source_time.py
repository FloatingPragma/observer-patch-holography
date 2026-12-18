"""Check the first harmonic, renewal inversion and withheld answers independently."""

from math import comb

import numpy as np
import pytest
from scipy.linalg import expm

from ...seeded_replay import check_draws
from ..charge import release as law
from . import audit, experiment, flight, inverse


def neutral(sender, travelling, rate):
    """Evolve two neutral columns on a specified path, stripping the marker amplitudes."""
    x = sender
    v = np.eye(6, dtype=complex)[:, 2:4]
    # At the ordinary rate all entries are dyadic Gaussian rationals.
    g = (1+1j)/2 if rate == 1 else (1-np.exp(-.5j*np.pi*rate))/2
    for t in range(12):
        for i in ((1, 3) if t % 2 == 0 else (0, 2, 4)):
            if x in (i, i+1):
                if travelling and t:
                    v[[i, i+1]] = v[[i+1, i]]
                    x = 2*i+1-x
            else:
                delta = g*(v[i]-v[i+1])
                v[i] -= delta
                v[i+1] += delta
    assert x == sender
    return v


def without_neutral(sender, mark, shifted, rate):
    """Separate single on the same links, no mirror phase, explicit outward and inward moves."""
    setup = flight.prepare(sender, mark, shifted)
    stock = {i: (mark if i == sender else 0) for i in range(6)}
    s = law.Sector(setup.edges, stock, setup.fluxes[0])
    where = [s.words.index(tuple(mark if k == i else 0 for k in range(6))) for i in range(6)]
    gates = [expm(-1j*rate*s._generator(layer))[np.ix_(where, where)] for layer in s.layers]
    path = list(range(6)) if sender == 0 else list(reversed(range(6)))
    cells = [sender]+path+path[::-1]
    result = 1.
    for t, (a, b) in enumerate(zip(cells, cells[1:])):
        u = gates[t % 2]
        result *= u[b, a]*u[sender, sender].conjugate()
    return result


@pytest.mark.parametrize("sender, mark", flight.SOURCES)
def test_fringes(sender, mark):
    for word in flight.shared.WORDS:
        rate = np.sqrt(1-flight.bias(word)**2)
        direct = neutral(sender, False, rate).conj().T @ neutral(sender, True, rate)
        if rate == 1:
            assert np.array_equal(direct, np.array([[1j, 1], [1, 1j]])/2)
        observed = []
        for shifted in (False, True):
            operators = flight.questions(sender, mark, shifted, rate)
            if rate == 1:
                alt = flight.questions(sender, mark, shifted, generator=True)
                np.testing.assert_allclose(operators, alt, rtol=0, atol=1e-12)
                copied = flight.questions(sender, mark, shifted, copied=True)
                assert np.max(abs(copied-copied[0, 0, 0, 0]*np.eye(2))) < 1e-12
            harmonic = np.einsum("a,aij->ij", flight.PHASES**5, operators[0]-operators[1])/22
            single = without_neutral(sender, mark, shifted, rate)
            np.testing.assert_allclose(harmonic, single*direct, atol=1e-13, rtol=0)
            observed.append(harmonic)
        ratio = observed[0]*observed[1].conj()
        np.testing.assert_allclose(np.angle(ratio), rate/3, rtol=0, atol=2e-11)


def test_renewal():
    # Build the transform from the tail probabilities of an unfinished first cycle.
    for a in (.32, .5, .61, 1/np.sqrt(2)):
        for z in (.997, 1.003):
            series = sum((z*(1-a*a)/4)**i*comb(2*i, i) for i in range(320))
            assert abs(series-1/np.sqrt(1-z+z*a*a)) < 1e-12
        m = experiment.PAIRS
        k = round(a*m)
        lo, hi = inverse.paired_rate(k, m)
        for z, count, end in ((.997, k, lo), (1.003, k+1, hi)):
            value = 1-(1-z)/np.sqrt(1-z+z*end*end)
            assert abs(count*np.log(value)-m*np.log(z)-np.log(.0025/24)) < 1e-8


def test_replay():
    check_draws(audit.observations(), experiment.experiment(),
                "1dd7434814395f7d8c225a0b36f12fea65d457f25ed18e4fe571ae1defb45c43")


def test_calibrations():
    data = audit.observations()
    # Held receiver and preparation keys are checked only after inversion.
    for probe, axis, setting, word, u, t, relative, rate in audit.results(data):
        r = flight.bias(word)
        lapse = np.sqrt(1-r*r)
        assert rate[0] <= lapse <= rate[1]
        assert u.radius < .000154 and u.smallest > .108
        if setting == "copied":
            assert t == (0., 90.) and u.inconsistent
            continue
        if setting == "scaled" and word != "0":
            assert u.inconsistent and t[0] <= 6*lapse <= t[1]
            assert relative[0] <= lapse <= relative[1] < 1
            continue
        assert t[0] <= 6 <= t[1]
        assert .9981 < relative[0] <= 1 <= relative[1] < 1.0019
        if word != "0":
            assert rate[1] < relative[0]
        source = r*np.eye(3)[flight.sky.AXES.index(axis)]
        assert np.linalg.norm(u.centre-source) <= u.radius
        assert not u.inconsistent and not u.misses
    for k, expected in ((24, 0), (28, 33), (32, 36)):
        count = sum(bad for (setting, w), _, _, bad, _ in audit.summary(data, 2**k)
                    if setting == "ordinary" and w != "0")
        assert count == expected
    # Loss of the three sharp contrasts must not give an apparently precise source.
    with pytest.raises(ValueError, match="three independent"):
        inverse.source(np.zeros((3, 2, 2, 11)), np.zeros((2, 11)), 2**42)
