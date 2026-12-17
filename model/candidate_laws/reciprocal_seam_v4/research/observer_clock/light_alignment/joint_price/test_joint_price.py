"""Check the charge line, energy balance, omitted channels and local path clocks."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

from . import bath, ground, meters, reading, supplier
from ..pair_source import loops


@pytest.fixture(scope="module")
def chart():
    return bath.field()


def test_gradient_and_measured_mode_scale(chart):
    c, d, curl = loops.geometry()
    bills = loops.certify(c, d, curl)[0]
    b = bath.booking(chart, (0, 1))
    for value, (i, j) in zip(b.static, product(range(2), repeat=2), strict=True):
        low, high = map(float, bills[i, j])
        factor = bath.CHI/loops.SCALE**2
        assert low*factor-1e-12 <= value <= high*factor+1e-12
    # Undo the principal log and recover all three ordinary electric squares.
    bare = bath.CHI*chart.gradient.T @ chart.gradient
    transverse = (chart.alpha.T*np.sin(chart.theta)) @ chart.alpha
    np.testing.assert_allclose(bare+transverse,
                               bath.CHI*chart.columns.T @ chart.columns, atol=1e-13)
    # The principal generator has a different electric write price.
    assert .26552 < bare[0, 0]+chart.theta @ chart.alpha[:, 0]**2 < .26554


def test_independent_memory_analyzers():
    rng = np.random.default_rng(77)
    branches = rng.normal(size=(4, 9))+1j*rng.normal(size=(4, 9))
    branches /= np.linalg.norm(branches, axis=1)[:, None]
    signs = meters.signs(branches @ branches.conj().T/4)
    np.testing.assert_allclose(signs, branches[[2, 1, 3]] @ branches[0].conj(), atol=1e-14)
    # Arbitrary local phases cancel in the joint difference, a joint clock error survives.
    phase = np.exp(1j*np.array([0., .3, -.7, .3-.7]))
    shifted = branches*phase[:, None]
    z = meters.signs(shifted @ shifted.conj().T/4)
    np.testing.assert_allclose(z[2]/(z[0]*z[1]), signs[2]/(signs[0]*signs[1]))
    shifted[3] *= np.exp(.1j)
    y = meters.signs(shifted @ shifted.conj().T/4)
    assert abs(np.angle(y[2]/z[2])-.1) < 1e-12


def test_decode_excludes_wrong_branch_and_survives_unresolved_lines():
    stops = 2**np.arange(meters.LAST+1)
    rng = np.random.default_rng(73)
    for delta in [-.45, .01234, .395]:
        p = .97
        z = p*np.exp(-1j*delta*stops)+(1-p)*np.exp(1j*stops*2.7)
        signs = 2*rng.binomial(meters.SHOTS, (1+np.stack((z.real, z.imag))/2)/2)
        x, y = 2*(signs/meters.SHOTS-1)
        estimate, radius = meters.decode(x+1j*y, p)
        assert abs(estimate-delta) < radius < 4e-10
    with pytest.raises(ValueError):
        meters.decode(-np.ones(meters.LAST+1), .97)
    with pytest.raises(ValueError):
        meters.decode(np.zeros(meters.LAST+1), .97)
    with pytest.raises(ValueError):
        meters.resolution(.4)
    with pytest.raises(ValueError):
        reading.read_counts(np.array([1, 2]))


def test_full_residual_by_direct_tensor_product():
    # Keep one force direction in a two-mode model, retain both in the check.
    theta = np.array([.56, .87])
    shift = np.outer([.1, -.07], [-.5, .5])
    b = bath.Booking(theta, np.array([[0], [1]]), np.array([.15, .16]), shift,
                     np.array([[1, 0]]))
    trial = ground.solve(b, 1, 3)
    v = trial.frame[:, 0]
    a = np.diag(np.sqrt(np.arange(1, 6)), 1)
    eye = np.eye(6)
    ops = [np.kron(a, eye), np.kron(eye, a)]
    state = np.zeros((2, 36))
    create = v[0]*ops[0].T+v[1]*ops[1].T
    phi = np.eye(36)[0]
    for k in range(4):
        state += trial.state[:, k, None]*phi
        phi = create @ phi/np.sqrt(k+1)
    price = np.kron(bath.G*np.array([[1., -1], [-1, 1]]), np.eye(36))
    for k in range(2):
        sl = slice(k*36, (k+1)*36)
        price[sl, sl] += b.static[k]*np.eye(36)
        for i in range(2):
            c = ops[i]+shift[i, k]*np.eye(36)
            price[sl, sl] += theta[i]*(c.T @ c)
    residual = np.linalg.norm(price @ state.ravel()-trial.energy*state.ravel())**2
    assert min(trial.residual[1:]) > 0
    np.testing.assert_allclose(sum(trial.residual), residual, atol=1e-15, rtol=0)
    exact = np.linalg.eigvalsh(price)
    assert trial.energy-trial.loss < exact[0] < trial.energy
    assert exact[1] > trial.second_floor
    # Check quadrature readings with actual creation and annihilation matrices.
    for i, t in enumerate(theta):
        out = []
        gain = np.sin(t/2)/np.sqrt(bath.CHI*np.sin(t))
        for n in range(4):
            moment = 0.
            for k, x in enumerate(state):
                c = ops[i]+shift[i, k]*np.eye(36)
                turn = expm(-1j*t*n*(c.T @ c))
                operator = gain*(np.exp(-.5j*t)*c+np.exp(.5j*t)*c.T)
                # The truncated oscillator only approximates a displaced rotation.
                moment += np.linalg.norm(operator @ turn @ x)**2
            out.append(moment-gain**2)
        np.testing.assert_allclose(meters.electric(trial)[:, i], out, atol=2e-8, rtol=0)


@pytest.mark.parametrize("rate", [bath.G, bath.G/2])
def test_shared_and_separate_baths(chart, rate):
    out = reading.compare(chart, rate, np.random.default_rng(reading.SEED))
    base = bath.CHI*(chart.gradient[:, 0] @ chart.gradient[:, 0])
    for case in out["single"]+[out["joint"], out["separate"]]:
        lo, hi = case["line"]
        assert base < lo <= hi < case["second_floor"]
        assert hi-lo < 9e-9
        assert abs(hi-case["work"]["total"]) < 1e-12
        assert case["work"]["fourth_error"] < 1e-12
        assert case["turn_floor"] > .009
        assert case["staged"]["success_floor"] > .97
        for result in (case["fresh"], case["staged"]["price"]):
            assert result[0] < lo-base <= hi-base < result[1]
        if "direct" in case:
            src = supplier.initial(chart)
            assert src["first_step"] == 13 and src["success_floor"] > .79
            assert case["direct"]["success_floor"] > .70
            direct = case["direct"]["price"]
            assert direct[0] < lo <= hi < direct[1]
            assert case["direct"]["first_step"] == 13+case["staged"]["first_step"]
        if "release" in case:
            assert case["release"]["tip_floor"] > (.38 if rate == bath.G else .28)
            assert case["release"]["back_floor"] > (.30 if rate == bath.G else .02)
        for prep in ("local", "centred"):
            lo1, hi1 = case[prep]["change"]
            assert case[prep]["launch_price"] > hi
            assert case[prep]["weight_floor"] > .97
            assert lo1 < lo-base <= hi-base < hi1
    assert out["sum_forecast"][1]+.00035 < out["joint"]["line"][0]
    assert out["joint"]["line"][1]+1.7e-7 < out["static_forecast"][0]
    if rate == bath.G:
        assert out["shared_change"][0] > 8e-9
        assert out["joint"]["local"]["change"][0] > out["separate"]["local"]["change"][1]
    else:
        assert out["shared_change"][1] < -1e-8
        assert out["joint"]["local"]["change"][1] < out["separate"]["local"]["change"][0]


def test_energy_fibres_and_same_supplier_cancellation():
    v = np.array([3, -1j, 1, 2j])/np.sqrt(15)
    gaps = np.array([2, 4, 4, 7])
    time = .718
    for credit in range(13):
        indices, gate = supplier.switch(v, gaps, credit)
        np.testing.assert_array_equal(indices, np.flatnonzero(gaps <= credit))
        np.testing.assert_allclose(gate.conj().T @ gate, np.eye(len(gate)), atol=1e-14)
        total = np.r_[0, gaps[indices]]
        bank = credit-total
        assert min(bank) >= 0
        psi = gate[:, 0]
        out = gate.conj().T @ (psi*np.exp(-1j*time*(total+bank)))
        np.testing.assert_allclose(out, np.eye(len(out))[0]*np.exp(-1j*time*credit),
                                   atol=1e-14)
    with pytest.raises(ValueError):
        supplier.switch(v*2, gaps, 7)
    with pytest.raises(ValueError):
        supplier.scan(.01, .02, .04, .9)


def test_fresh_receiver_by_both_register_histories():
    # Two positive ladders with independent fresh amplitudes. Keep the first
    # register as an unobserved bystander through the second exchange.
    n = 16
    price = np.array([1, 5, 5, 9])
    amplitude = np.array([1j, 1, -2j, 1])/np.sqrt(7)
    state = np.zeros(3*n, complex)
    state[n:2*n] = 1/np.sqrt(n)
    t = .7
    incoming = np.zeros((len(price), 3*n), complex)
    for a in range(n, 2*n):
        kept, gate = supplier.switch(amplitude, price, a)
        incoming[kept, a-price[kept]] += gate[1:, 0]*state[a]
    outgoing = np.zeros((3*n, 3*n), complex)
    for a in range(n, 2*n):
        for k, e in enumerate(price):
            kept, gate = supplier.switch(amplitude, price, a+e)
            j = 1+list(kept).index(k)
            outgoing[:, a+e] += (incoming[k]*np.exp(-1j*t*(np.arange(3*n)+e))
                                  *state[a]*gate.conj().T[0, j])
    ref = state*np.exp(-1j*t*np.arange(3*n))
    result = np.vdot(np.outer(ref, state), outgoing)
    expected = (abs(amplitude)**2*(1-price/n)**2) @ np.exp(-1j*t*price)
    np.testing.assert_allclose(result, expected, rtol=0, atol=1e-14)


def test_turn_bound_is_attained_and_an_opposite_price_is_invisible():
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    a, b = (z+x)/np.sqrt(2), (z-x)/np.sqrt(2)
    np.testing.assert_allclose(a @ b + b @ a, 0, atol=1e-15)
    assert abs(a[1, 0]**2+b[1, 0]**2-1) < 1e-15
    # Every active placement contains one lower and exactly one dual.
    for shift in (-.03, .014):
        charges = np.array([[0, 0], *([[1, 1]]*4)])
        np.testing.assert_array_equal(charges @ [shift, -shift], 0)
        assert (charges @ [shift, shift])[1] == 2*shift
