"""Audit signed winding, time filtering, work, vacuum noise and the observer inverse."""

from math import sqrt

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_flow as f


def test_route_writes_and_both_charge_copies():
    sites, _, d, faces, lift = f.g.graph()
    stationary = lift*f.opening()[:-1, :]
    assert stationary.dot(stationary) == 45
    assert (faces.T*faces) == 7*sp.eye(3)-sp.ones(3)
    for route, winding in ((f.RING, [1, 0, 0]), (f.LARGE, [1, 1, 0])):
        turn = sp.zeros(15, 1)
        for i, a in enumerate(route):
            b = route[(i+1) % len(route)]
            for label, amount in ((4, 0), (5, 3), (6, 3)):
                x = f.c.p.swap_term(label, 0)
                y = f.c.p.swap_term(0, label)
                assert x.flux == -y.flux == amount
                assert (x.left, x.right) == (0, label)
            turn += f.g.write((a, b))
        assert turn == 3*faces*sp.Matrix(winding)
        assert d*turn == sp.zeros(len(sites), 1)
    for config in f.instruments().values():
        locations = [f.H]*len(config["labels"])
        for moves in config["moves"]:
            for lane, a, b in moves:
                assert a == locations[lane]
                locations[lane] = b
        assert set(locations) == {f.H}


def test_clock_filter_and_a_one_period_counterexample():
    z = sp.Symbol("z")
    for period in (6, 10, 12):
        w = f.filter_weights(period)
        assert min(w) > 0 and sum(w) == 1
        assert all(sum(w[i::period]) == sp.Rational(1, period) for i in range(period))
        poly = sum(t*z**i for i, t in enumerate(w))
        for lam in (4, 7):
            assert sp.rem(poly, z**2-(2-f.STEP**2*lam)*z+1, z) == 0
    _, fields, _ = f.trace(f.plan())
    assert sum(a[1][0] for a in fields[:6])/6 != -sp.Rational(3, 2)


def test_periodic_solution_independent_of_finite_filter():
    # Solve the forced fixed point from scratch in the six radiative coordinates.
    _, edges, _, c, _ = f.g.graph()
    c = np.array(c, float)
    gram = c.T@c
    h = 1/3
    eye = np.eye(3)
    step = np.block([[eye-h*h*gram, h*eye], [-h*gram, eye]])
    for name in ("single", "reverse", "slow", "burst", "large"):
        config = f.instruments()[name]
        period = len(config["moves"])
        kicks = []
        for motions in config["moves"]:
            e = np.zeros(len(edges))
            for _, x, y in motions:
                e[edges.index(tuple(sorted((x, y))))] += 3 if x < y else -3
            kicks.append(np.r_[np.linalg.solve(gram, c.T@e), np.zeros(3)])
        z = np.zeros(6)
        for v in kicks:
            z = step@(z+v)
        z = np.linalg.solve(np.eye(6)-np.linalg.matrix_power(step, period), z)
        values = []
        for v in kicks:
            z = step@(z+v)
            values.append(z[3:])
        raw = f.trace(config)[0]
        read = f.decode(np.vectorize(lambda a: float(sp.Rational(a)))(raw), period)
        np.testing.assert_allclose(read, np.mean(values, axis=0), atol=1e-12)


def test_preserved_work_and_magnetic_part_for_all_controls():
    rng = np.random.default_rng(16)
    expected = dict(single=72, slow=72, burst=72, reverse=72, large=100,
                    double=72, together=18, opposite=None, neutral=None)
    records = {}
    for key, plan in f.instruments().items():
        row = f.summarize(plan, .000714, rng)
        records[key] = row
        target = 1/expected[key] if expected[key] else 0.
        assert row["coefficient"][0] <= target <= row["coefficient"][1]
        assert 0 <= sp.Rational(row["spread"])
        assert abs(2*float(sp.Rational(row["mean_magnetic"]))/row["speed"]**2-target) < 1e-15
        assert len(row["trace_sha256"]) == 64
    assert records["burst"]["first_cycle_work"] != records["slow"]["first_cycle_work"]
    assert records["reverse"]["field"][0] == "3/2"
    assert records["single"]["field"][0] == "-3/2"


def test_vacuum_noise_by_covariance_propagation():
    _, _, _, c, _ = f.g.graph()
    lam, u = np.linalg.eigh(np.array(c.T*c, float))
    values = np.zeros(15)
    for value, column in zip(lam, u.T, strict=True):
        omega = sqrt(value*(1-value/36))
        # Inverse of the conserved quadratic, rescaled to minimum uncertainty.
        alpha = sqrt(value)/3
        step = np.array([[1-alpha**2, alpha], [-alpha, 1.]])
        metric = np.array([[1., -alpha/2], [-alpha/2, 1.]])
        covariance = 9*omega*np.linalg.inv(metric)
        np.testing.assert_allclose(step@covariance@step.T, covariance, atol=1e-13)
        values += covariance[0, 0]*(np.array(c, float)@column)**2/value
    np.testing.assert_allclose(values[f.taps()], 3/sqrt(4*8/9)+6/sqrt(7*29/36))
