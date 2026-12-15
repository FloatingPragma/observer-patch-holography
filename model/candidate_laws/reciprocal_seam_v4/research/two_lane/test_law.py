"""Check the spectral reduction, the controller, joint payment and symmetry limits."""

from itertools import combinations, permutations, product
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import apparatus, exchange, guide, motion, prepare, supply, switch

G = pi/4
N = guide.WIDTH


@pytest.fixture(scope="module")
def launch():
    return prepare.Fill(guide.graph()).run()


def test_price_and_preparation(launch):
    rho, proof = launch
    values, modes = np.linalg.eigh(guide.graph()-3*G*np.eye(N))
    energy = [s*G*np.hypot(1, 2*np.sin(k*pi/16)) for k in range(16)
              for s in (-1, 1) for _ in range(2)]
    np.testing.assert_allclose(values, sorted(energy), rtol=0, atol=1e-14)
    assert proof["reverse"] < 1e-12 and proof["orthogonal"] < 1e-12
    assert proof["leak"] < 128/2**64
    assert abs(values[:32].sum()-proof["work"]) < 1e-11
    # Compare independently with all lower modes, including the two tied at the edge.
    low = modes[:, :32]
    assert np.linalg.norm(rho-low @ low.T) < 1e-9
    f = prepare.Fill(guide.graph())
    y = f.send(f.initial)
    assert np.linalg.norm(modes[:, 32:].T @ y[0])**2 < 128/2**64
    _, less = prepare.Fill(guide.graph(), 1).run()
    assert less["leak"] > 1e-3
    with pytest.raises(ValueError):
        prepare.Fill(guide.graph(stagger=1))


def test_taps_even_at_edge():
    for n in (1, 8, 32):
        for t in np.linspace(G, G*5**.5, 65):
            taps = prepare.taps(n)
            p = taps @ np.sin(t*(2*np.arange(len(taps))+1))
            assert 0-5e-14 <= 1-p <= 2.**(-n)+5e-14


def test_all_poles_and_charges():
    for pole in range(12):
        for q in (-3, -1, 0, 1, 3):
            assert abs(guide.cap(q, pole)**2-(-1)**q) < 1e-13
    assert np.array_equal(guide.graph(1), guide.graph(-3))
    assert np.array_equal(guide.graph(0), guide.graph(unwind=True))
    assert not np.array_equal(guide.graph(1, depth=1), guide.graph(-3, depth=1))


def test_three_scheduled_contacts_change_the_arrival():
    a = guide.port(0)*guide.mark(4)
    target = expm(-1j*guide.graph()) @ a
    expected = np.linalg.norm(target[:32])**2
    assert .36242 < expected < .36243
    pulses = [expm(-1j*guide.links(N, [e])) for e in guide.edges()]
    for first, second, third in permutations(pulses):
        y = third @ second @ first @ a
        assert abs(np.linalg.norm(y[:32])**2-expected) > .13


def test_switches_charge_and_ledger(launch):
    filled, _ = launch
    for case, direction in zip(apparatus.CASES, (1, -1, 0), strict=True):
        before = apparatus.start(filled, case)
        out = apparatus.launch(filled, case, 2)
        assert abs(apparatus.admission(filled, case)-1) < 1e-12
        assert abs(apparatus.charges(out)-32-direction) < 1e-12
        u = guide.coupler(*apparatus.indices(case), 2)
        assert np.linalg.norm(guide.apply(out, u)-before) < 1e-12
        for depth in (0, 1):
            bills = switch.audit(filled, case, depth=depth)
            assert len(bills) == 33 and sum(map(abs, bills)) > 150
            expected = (G if direction else 2*G)+direction*depth/12
            assert abs(sum(bills)-expected) < 1e-11


def test_joint_field_payments():
    for n in range(1, 34):
        assert supply.audit(n)["sites"] == 5*n
    # All words on a miniature guide, as well as additions on a full guide.
    assert len({supply.price(word) for word in product((0, 1), repeat=8)}) == 1
    assert len({supply.price([1]*k+[0]*(64-k)) for k in range(34)}) == 1


def test_graded_evolution_on_paid_words():
    # Build every graded contact on four seats. Compare the induced two-stock map.
    h = np.zeros((4, 4))
    words = list(combinations(range(4), 2))
    H = np.zeros((len(words), len(words)))
    for i, j, s in ((0, 1, 1), (2, 3, -1), (0, 2, -1), (1, 3, -1)):
        h[np.ix_([i, j], [i, j])] += G*(np.eye(2)-s*guide.X)
        for k, w in enumerate(words):
            bits = [int(a in w) for a in range(4)]
            price = supply.price(bits)
            if bits[i] == bits[j]:
                H[k, k] += 2*G*bits[i]
            else:
                H[k, k] += G
                bits[i], bits[j] = bits[j], bits[i]
                assert supply.price(bits) == price
                sign = (-1)**sum(bits[i+1:j])
                H[words.index(tuple(np.flatnonzero(bits))), k] -= s*sign*G
    u = expm(-1j*h)
    v = [[np.linalg.det(u[np.ix_(a, b)]) for b in words] for a in words]
    np.testing.assert_allclose(expm(-1j*H), v, rtol=0, atol=1e-13)


def test_all_motion_cannot_replace_the_work_meter(launch):
    rho, _ = launch
    x = guide.GAMMA @ rho.conj() @ guide.GAMMA
    free = guide.graph()-3*G*np.eye(N)
    assert np.trace(rho @ free).real < -42
    assert np.trace(x @ free).real > 42
    for t in (0, .35, 5, 26, 201):
        u = expm(-1j*t*guide.graph())
        m, n = [motion.AXES.conj()[:, None]*guide.apply(y, u)*motion.AXES for y in (rho, x)]
        np.testing.assert_allclose(m.real, n.real, rtol=0, atol=1e-12)


def test_degenerate_spatial_actions():
    p, j, shift = exchange.turns()
    h = guide.graph()
    for a in (p, j):
        assert np.linalg.norm(a @ h-h @ a) < 1e-12
        assert np.array_equal(a.T @ a, np.eye(N))
    assert np.array_equal(p @ j, -j @ p)
    assert np.array_equal(j @ j, -shift)
    assert np.linalg.norm(j @ guide.port(0)-guide.port(1, 1)) < 1e-14
    # The commutant inside one arbitrary four-by-four block per cell has rank two.
    columns = []
    for k in range(16):
        ids = np.array([0, 1, 32, 33])+2*k
        for a, b in product(ids, repeat=2):
            c = np.zeros_like(h)
            c[a] += h[b]
            c[:, b] -= h[:, a]
            columns.append(c.flatten())
    m = np.stack(columns)
    assert (np.linalg.eigvalsh(m @ m.T) < 1e-10).sum() == 2


def test_signed_routes():
    for bits in product(range(2), repeat=3):
        i, j, k = bits
        for graded in (True, False):
            out, s = exchange.route(bits, graded=graded, repeat=False)
            assert out == (j, i, k)
            assert s == (-1)**(graded*i*j)
            assert exchange.route(bits, graded=graded, repeat=True) == (bits, 1)
