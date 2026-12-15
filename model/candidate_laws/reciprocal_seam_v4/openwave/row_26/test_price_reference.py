"""Two consecutive active prices vs the end reports and ordered interior labels."""

import json
import numpy as np

from . import exterior_balance as e, price_cycle as cycle

EYE = np.eye(81)
P = [EYE - e.turn(i).real for i in range(3)]
H = P[0] + P[2]
DATA = json.loads(e.OUT.read_bytes())


def test_exact_mean_on_both_origins():
    reverse = np.arange(27).reshape(3, 3, 3).transpose(2, 1, 0).ravel()
    for origin in ("B", "A"):
        first = EYE if origin == "B" else e.A
        q = e.ordered(origin)
        left = np.kron(q, np.eye(3))
        right = np.kron(np.eye(3), q[np.ix_(reverse, reverse)])
        native = first.conj().T @ (P[1] + e.MID.conj().T @ H @ e.MID) @ first
        np.testing.assert_array_equal((left + right) / 2, native)
        effects = e.detector()
        # Both end mismatches, then 1:4:1. e.detector gives effects
        # conditional on the mismatches. Check every interior column.
        outside = (
            first.conj().T @ (effects[0] + 4 * effects[1] + effects[2]) @ first / 6
        )
        np.testing.assert_allclose(17 * EYE - 48 * outside, native, rtol=0, atol=2e-13)


def readings(origin, rho):
    # Prepare the desired B input by a fresh start one visit earlier.
    # The two extra factors are spectators here, in a fixed colour.
    x = e.A.conj().T @ rho @ e.A if origin == "B" else rho
    pad = np.diag([1, 0, 0])
    initial = np.kron(pad, np.kron(x, pad))
    middle = cycle.turn(initial, cycle.wall.A)
    after = cycle.turn(middle, [2])
    row = {
        "before": cycle.endpoints(initial),
        "middle": cycle.repeat(middle, 2),
        "after": cycle.endpoints(after),
    }
    row = {
        k: np.rint(cycle.UNIT * np.array(y)).astype(int).tolist()
        for k, y in row.items()
    }
    h0 = 6 - np.sum(row["before"]) / cycle.UNIT
    h2 = 6 - np.sum(row["after"]) / cycle.UNIT
    pb = 3 - np.sum(row["middle"]) / cycle.UNIT
    return np.array([h0, pb, h2, cycle.work(row), pb + h2, cycle.pressure(row)])


def test_same_ordered_reference_shared_records_and_controls():
    expected = {
        ("A", "sum"): [0.275710849, 0.549705169, -0.071321112, 0.825416018],
        ("A", "difference"): [0.299694891, 0.559951416, -0.061074865, 0.859646307],
        ("B", "sum"): [0.310513141, 0.514902877, -0.106123404, 0.825416018],
        ("B", "difference"): [0.310513141, 0.549133166, -0.071893116, 0.859646307],
    }
    results = {}
    for origin, name, rho in e.preparations():
        values = readings(origin, rho)
        results[origin, name] = values
        obs = DATA["records"][origin][name]
        mean = np.mean(obs["scores"]) / e.UNIT
        outside = 9 * obs["flags"][1] / e.UNIT
        assert abs(values[4] - mean) < 2e-11
        assert abs(values[4] - (17 - 48 * outside)) < 3e-9
        if (origin, name) in expected:
            np.testing.assert_allclose(
                values[1:5], expected[origin, name], rtol=0, atol=6e-10
            )
        if name == "reference":
            for sign in (-1, 1):
                _, mixed = e.shared_pointer.pointer(rho, e.WORDS, (0, 2), sign, False)
                if sign == -1:
                    control = mixed
                else:
                    np.testing.assert_array_equal(mixed, control)
    delta = results["A", "difference"] - results["A", "sum"]
    assert abs(delta[4] - delta[5]) < 1e-11
    assert abs(delta[5] - 0.034230289) < 6e-10
    for origin, gap in (("A", -0.5), ("B", 0.5)):
        moving = results[origin, "motion_plus"] - results[origin, "motion_minus"]
        assert abs(moving[4] - gap) < 1e-11


def test_all_live_exchange_derivative_both_origins():
    """Pull the three changes of active exposure back through the native turns."""
    from . import test_pair_pressure as full

    p = full.P
    weights = (
        (-0.5, 0, 1, 0, -0.5),
        (0, 0.5, 0, 0.5, 0),
        (1, 0, 0, 0, 1),
    )
    layers = (full.B, full.A, full.B)
    for origin in (0, 1):
        prefix = full.A if origin else full.IDENTITY
        answer = full.ZERO
        for layer, row, active in zip(
            layers, weights, ((0, 2, 4), (1, 3), (0, 2, 4)), strict=True
        ):
            x = sum(z * y for z, y in zip(row, p, strict=True))
            for i in range(5):
                assert not row[i] or i in active
            assert not (layer @ x - x @ layer).count_nonzero()
            answer = answer + full.adj(prefix) @ x @ prefix
            prefix = layer @ prefix
        direct = full.scores(origin)[0]
        assert not (answer - (direct[2] + direct[3]) / 2).count_nonzero()


def test_modulo_cover_and_missing_matrix_element():
    """One period checks all future contacts by the binary edge recurrence."""
    from . import six_radii as s

    # F2 reduction of (1+i) times each marker turn. A wait gives zero.
    edge = np.diff(np.eye(6, dtype=int), axis=0) % 2
    start = np.eye(6, dtype=int)[:, [0, 5]]
    expected = ({0}, {1}, {0, 2}, {3}, {2, 4}, {1})
    for t, support in enumerate(expected):
        active = np.arange(t % 2, 5, 2)
        incidence = edge[active]
        values = incidence @ start % 2
        assert set(active[values[:, 0] == 1]) == support
        assert set(active[values[:, 1] == 1]) == {4 - j for j in support}
        if t:
            assert np.all(values.sum(axis=1) > 0)
        if t == 1:
            cycle_start = values
        reduced = incidence.T @ incidence % 2
        gate = s.A if t % 2 else s.B
        scaled = (1 + 1j) * gate
        np.testing.assert_array_equal((scaled.real + scaled.imag) % 2, reduced)
        start = reduced @ start % 2
    np.testing.assert_array_equal(values, cycle_start)
    # The initial A if present commutes with its two odd projectors.
    for i in (1, 3):
        np.testing.assert_array_equal(s.A @ s.P[i] @ s.A.conj().T, s.P[i])
    target = s.P[2] + s.T[2].conj().T @ (s.P[1] + s.P[3]) @ s.T[2]
    assert not target[[0, 5]].any()
    assert all(x[1, 3] == 0 for x in s.P)
    assert target[1, 3] == -(1 + 1j) / 4
