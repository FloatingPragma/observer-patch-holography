"""Check the slow-sector elimination, the sign refusal and two velocity measurements."""

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ..causal_range import signal
from ..energy_ports.test_ports import small
from ..joint_price import bath
from . import experiment, gap, motion, pulse, velocity


def test_slow_comparison():
    # Build three independent number ladders. Two different soft inputs can
    # create the same final population. Keep their interference in the Schur term.
    data = small()[0]
    dim = 5
    down = np.diag(np.sqrt(np.arange(1, dim)), 1)
    theta = np.array([.055, .061, .165])
    alpha = np.array([[.021, -.011, .048], [-.017, .015, .039], [.013, .023, -.032]])
    size = dim**3
    states = np.indices((dim,)*3).reshape(3, -1)
    prices = np.array([.19, .23, .17])
    energy = theta @ states
    h = np.diag((np.repeat(prices, 2)[:, None]+energy).ravel()).astype(complex)
    for (i, j), turn, shifts in zip(data.edges, data.turns, alpha, strict=True):
        transfer = turn
        for x in shifts:
            transfer = np.kron(transfer, expm(x*(down.T-down)))
        rows = np.zeros((2*size, len(h)), complex)
        rows[:, 2*i*size:2*(i+1)*size] = -transfer
        rows[:, 2*j*size:2*(j+1)*size] = np.eye(2*size)
        h += bath.G*(rows.conj().T @ rows)
    vac = np.arange(6)*size
    slow = (vac[:, None]+[dim**2, dim]).ravel()
    rest = np.setdiff1d(np.arange(len(h)), np.r_[vac, slow])
    vacuum = np.exp(-np.sum(alpha**2, axis=1)/2)
    block = bath.G*signal.projected(data, 3, vacuum)
    target = .245
    delta = target-min(prices)
    matrix, tail, gram = gap.reduced(data, 3, theta, alpha, prices, block, min(prices),
                                     target, gap.SOFT, 2, gap.SHARE)
    coupling = h[np.ix_(np.r_[slow, rest], vac)]
    np.testing.assert_allclose(gram.toarray(), coupling.conj().T @ coupling, atol=1e-12, rtol=0)
    off = h[np.ix_(rest, slow)]
    exact = h[np.ix_(slow, slow)]-off.conj().T @ (off/(energy[rest % size, None]-delta))
    lower = np.kron(matrix.toarray()-tail*np.eye(6), np.eye(2))
    assert np.linalg.eigvalsh(exact-lower).min() > 0
    with pytest.raises(ValueError):
        gap.correction(data, theta, alpha, 2, .11, gap.SOFT)


def test_sign_in_a_degenerate_window():
    # Two distinct affordable prices with a rotated eigenbasis. The strongest
    # surviving superposition need not be the cheapest eigenvector.
    p = np.array([.91, .21])
    s, t = np.diag(np.sqrt(p)), np.diag(np.sqrt(1-p))
    a = np.vstack((s, t))
    b = np.vstack((-t, s))
    h = a @ np.array([[.16, .01], [.01, .164]]) @ a.T+b @ np.diag([.57, .47]) @ b.T

    def low(z):
        return np.linalg.eigvalsh(z).min()

    r = h[2:, :2]
    v, u = low(h[:2, :2]), low(h[2:, 2:])
    offset = min(.17, low(h[:2, :2]-r.T @ r))
    bound = experiment.refusal(.18, v, u, offset, np.linalg.norm(r, 2)**2)
    surviving = a.T @ np.diag([1, 1, -1, -1]) @ a
    assert 0 < bound["reject"] <= 1-np.linalg.norm(surviving, 2)**2
    assert bound["minimum"] <= min(p) and bound["excited"] <= 1-max(p)
    with pytest.raises(ValueError):
        experiment.refusal(v, v, u, .1, .5)


def test_steps_and_inertia():
    rng = np.random.default_rng(2026120113)
    r = rng.normal(size=(8, 8))+1j*rng.normal(size=(8, 8))
    h = r @ r.conj().T/25+.1*np.eye(8)
    prices, u = np.linalg.eigh(h)
    assert motion.inertia(csr_matrix(h), np.mean(prices[3:5])) == 4
    x = rng.normal(size=(4, 3))
    v = u[:, :4]
    inv, full, band = velocity.columns(csr_matrix(h), v, r[:, :7], x)
    f = expm(-1j*h)
    a = v @ (v.conj().T @ r[:, :7])
    a /= np.linalg.norm(a, axis=0)
    for k, stop in enumerate(velocity.TIMES):
        z = np.linalg.matrix_power(f, stop) @ a
        span = slice(7*k, 7*(k+1))
        expected = np.sum(abs(np.linalg.solve(h, z))**2, axis=0)
        np.testing.assert_allclose(expected, inv[span], atol=1e-11, rtol=0)
        for i, x_i in enumerate(x.T):
            mark = np.diag(np.repeat(x_i, 2))
            steps = (f.conj().T @ mark @ f-mark) @ z
            np.testing.assert_allclose(steps, full[i, :, span], atol=1e-12, rtol=0)
            np.testing.assert_allclose(v.conj().T @ steps, band[i, :, span], atol=1e-12, rtol=0)


def test_balanced_free_motion():
    axes = np.array([[2., .1, .3], [0., 1., -.2], [0., 0., .7]])
    p = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0],
                  [1, 0, 1], [0, 1, -1], [0, 0, 0]]).T
    mass = .32
    energy = np.sqrt(mass**2+np.sum(p*p, axis=0))
    speed = np.linalg.solve(axes, p/energy)
    # Opposite components cancel in every mean and add in each square.
    steps = np.stack((speed, -speed), axis=1)/np.sqrt(2)
    a = np.tile(velocity.observations(1/energy**2, steps), (3, 1))
    result = velocity.release_fit(a)
    np.testing.assert_allclose(velocity.metric(result["release"]), axes.T @ axes, atol=1e-13)
    assert result["release"][-1] == pytest.approx(mass**2) and max(result["error"]) < 1e-12
    with pytest.raises(ValueError, match="separating"):
        velocity.fit(a)
    with pytest.raises(ValueError, match="constant"):
        velocity.drift(a)


def test_pulse():
    test = pulse.forecast()
    t = test["counts"]
    live = np.linspace(float(pulse.FIELD), float(pulse.CREDIT), 10001)
    assert min(np.sin(t*np.sqrt(live))**2) > test["full_min"] > .64
    floor = float(pulse.LOW)
    control = np.linspace(floor, float(pulse.CREDIT), 10001)
    # Give as much weight to the second point as the mean allows.
    p = np.minimum(1, (float(pulse.HIGH)-floor)/np.maximum(control-floor, 1e-12))
    rates = p*np.sin(t*np.sqrt(control))**2+(1-p)*np.sin(t*np.sqrt(floor))**2
    assert max(rates) < test["control_max"] < .103
    assert test["control_purchase"] > .947 and test["risk"] < .0014


def test_registered_field():
    results = experiment.experiment()
    field = results["field"]
    assert results["active"] == 5111 and results["cycles"] == results["modes"] == 1677
    assert field["excited"] >= .22194 and field["price"] >= .19194
    assert field["minimum_at_218"] > .00009
    assert max(results["transfer"]["upper"].values()) < .17371
    for key in ("excited_error", "error", "offset_error"):
        assert 0 < field[key] < 6e-6
    assert set(results["settings"]) == {"observers", "ports", "volume"}
    for row in results["settings"].values():
        assert row["upper"] < .21299 < .2138 < row["vacuum"]
        assert row["offer"]["original"] > .0143 and row["sign"]["reject"] > .000068
        assert row["attempts"] < 1_900_000
    assert set(results["control"]) == {12, 18}
    for record in results["control"].values():
        band = record["spectrum"]
        assert band["count"] == 91 and band["residual"] < 1e-10
        assert band["low"] < .22257 < band["bottom"]+.05 < .223 < band["high"]
        for name in ("corners", "electric"):
            obs = record[name]
            assert min(obs["probability"]) > .99726
            assert .608 < min(obs["work"]) <= max(obs["work"]) < .799
            assert .12 < min(obs["second_moment"]) <= max(obs["second_moment"]) < .193
            assert min(obs["first"]["along"][2]) > .172
            assert min(obs["bend"]["along"][2]) > .68
            assert .0055 < min(obs["low_error"]) <= max(obs["low_error"]) < .01
            for mode in ("full", "low"):
                case = obs["velocity"][mode]
                assert (min(case["axes"]) > 0) == (mode == "full" and name == "electric")
                assert case["error"][0] < 1e-12 and case["error"][-1] > .001
                assert .0001 < case["certificate"]["lower"] <= case["upper"] < .002
                assert case["drift"]["relative"] > 0
                # Check the dual bound separately for the reported rows.
                a = np.array(case["rows"])
                y = np.array(case["certificate"]["weights"])/1e12
                z = y @ a
                z[3:6] /= 2
                assert np.linalg.eigvalsh(velocity.metric(z)).min() > 0 and z[6] > 0
                assert max(abs(a @ case["positive"]-1)) >= -y.sum()/sum(abs(y))
