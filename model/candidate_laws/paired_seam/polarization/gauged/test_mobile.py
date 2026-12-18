"""Check geometry, the projected Hamiltonian, spectral isolation and remote readings."""

from itertools import product
from math import sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from ....reciprocal_seam_v6.geometry import load_sphere
from ...reader import Band
from ..hole import detect
from ..law import Law, hopping
from ..selection import transport_bounds
from .balanced import curved_error
from .flat import surface
from .flight import predict
from .law import ANGLE, MEAN, ORDER, Gauge, charges
from .mobile import ACTIVE, cluster, forecast, isolation, unblind


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_correct_measured_curls_and_check_isolation(level):
    g = load_sphere(level)
    maps = surface(g)
    rng = np.random.default_rng(51511)
    a = rng.integers(ORDER, size=len(g["ei"]))
    raw = maps.incidence @ a
    shifts = maps.correct(raw % ORDER)
    assert not np.any((maps.incidence @ (a+shifts)) % ORDER)
    assert len(maps.tree) == len(raw)-1
    raw[-1] += 1
    with pytest.raises(ValueError):
        maps.correct(raw)
    proof = isolation(g, ACTIVE)
    assert proof.removed.rank == 2*g["n"]
    assert proof.counts[:4] == (0, 0, 6, 12)
    assert proof.spread_per_face < 1.124
    assert proof.removed.separation > 7.74
    assert proof.removed.sine < .00175
    assert proof.removed.energy_error < .000024


def test_remote_records_on_the_first_sphere():
    g = load_sphere(1)
    out = forecast(g)
    assert out["missed_band_after_success"] < 6e-6
    assert 11.999 < out["transfer_threshold"].low < 12 < out["transfer_threshold"].high < 12.014
    assert set(out["receivers"]) == {0, 16, 12}
    r = out["receivers"][12]
    assert r["initial"].high < .0001 < .0379 < r["later"].low < r["later"].high < .0384
    with pytest.raises(ValueError):
        isolation(g, Gauge("electric", kappa=1, beta=64))
    with pytest.raises(ValueError):
        isolation(g, Gauge("electric", kappa=0, beta=0))
    with pytest.raises(ValueError):
        isolation(g, Gauge("global", kappa=0, beta=64))


@pytest.mark.parametrize("branch", ["electric", "centre", "global"])
def test_all_remote_count_words(branch):
    q = charges(branch)
    for n in product(range(5), repeat=5):
        d = sum(p*(k-2) for p, k in zip(q, n, strict=True))
        readings = unblind(d % ORDER, (*n[:3], n[4]), q)
        assert readings == (tuple(range(5)) if not q[3] else (n[3],))
    with pytest.raises(ValueError):
        unblind(6 if branch == "global" else 1, (2, 2, 2, 2), q)


def test_sparse_flight_against_direct_propagation():
    g = load_sphere(1)
    t = hopping(g)
    b = transport_bounds(t).norm_squared
    _, _, observed, _ = detect(Law(), t, -2, 8)
    for delta in (0., .0003):
        predictions = predict(t, b, Band(12-2*delta, 12), Band(8, 8+delta))
        assert all(p.low <= x <= p.high for p, x in zip(predictions, observed, strict=True))
    with pytest.raises(ValueError):
        predict(t, b, Band(1, 2), Band(0, 1))


def test_energy_spread_against_changed_links():
    g = load_sphere(1)
    bound = isolation(g, ACTIVE).spread_per_face
    law = Law()

    def energy(a):
        total = 0.
        for component, name in [(0, "colour"), (3, "weak")]:
            strength, copies = law.blocks()[name]
            copies -= int(name == "weak")  # The second weak line is neutral.
            lam = np.linalg.eigvalsh(ACTIVE.transport(g, component, a).toarray())
            total -= copies*np.hypot(2*strength, lam).sum()
        return total

    a = np.zeros(len(g["ei"]), dtype=int)
    reference = energy(a)
    for i in [0, 7, 37, 45, 98]:
        a[i] = 3
        defects = np.count_nonzero((surface(g).incidence @ a) % ORDER)
        assert abs(energy(a)-reference) <= defects*bound


def test_three_link_reduction():
    # Two homes and three parallel contacts, one active hop. Gauge-fix
    # a0=0, leaving the two relative connections. One component with
    # one spin at number one (one removal), compensated at the source.
    kappa, beta = .012, 36.
    t = np.array([[.4, .9j], [-.9j, -.2]])
    m = 3.
    b = np.block([[t, m*np.eye(2)], [m*np.eye(2), -t]])
    bare, vectors = np.linalg.eigh(b)
    x, y = np.indices((ORDER, ORDER)).reshape(2, -1)
    cost = beta*(3-np.cos(ANGLE*x)-np.cos(ANGLE*y)-np.cos(ANGLE*(x-y)))
    shift = np.roll(np.eye(ORDER), 1, axis=0)
    u = np.kron(shift, np.eye(ORDER))
    v = np.kron(np.eye(ORDER), shift)
    # Raising the fixed link shifts both others down and twists the receiver.
    phase = np.diag(np.exp(-1j*ANGLE*3*np.array([-1, 0, -1, 0])))
    links = np.kron(u+v, np.eye(4)) + np.kron((u@v).T, phase)
    flat_shift = 3*kappa*MEAN
    full = np.kron(np.eye(ORDER**2), b) + np.kron(np.diag(cost+flat_shift), np.eye(4))
    full -= kappa*MEAN*(links+links.conj().T)/2
    height = min(cost[1:])+bare[0]-flat_shift-bare[1]
    result = cluster(2, min(bare[2]-bare[1]-flat_shift, height), kappa*MEAN*sqrt(3/2))
    eig, states = np.linalg.eigh(full)
    assert eig[2]-eig[1] >= result.separation
    assert 0 < bare[0]+flat_shift-eig[0] <= result.energy_error
    initial = np.zeros(len(full), complex)
    initial[:4] = vectors[:, :2].sum(axis=1)/sqrt(2)
    assert np.linalg.norm(states[:, 2:].conj().T @ initial) <= result.sine
    duration = .6
    out = states @ (np.exp(-1j*duration*eig)*(states.conj().T @ initial))
    ref = expm(-1j*duration*b) @ initial[:4]
    diff = np.linalg.norm(out[1::2])**2 - np.linalg.norm(ref[1::2])**2
    assert 1e-12 < abs(diff) <= result.receiving_error(kappa*MEAN*sqrt(3/2), 0, duration)
    assert abs(diff) <= curved_error(height, kappa*MEAN*sqrt(3/2), 0, duration)
