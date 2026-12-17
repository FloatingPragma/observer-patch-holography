"""Independent preparations and direct detectors on the enrolled contacts."""

from copy import deepcopy
from itertools import combinations, permutations, product

import networkx as nx
import numpy as np
import pytest

from . import end_certificate as exact
from . import end_map as geometry
from . import end_tracks as tracks
from .registration import digest
from .test_boundary_ruler import BIG, ORDERS, gates
from .test_motion import same, saved

ENDS = "AFEHI"
CONTACTS = sorted(edge for layer in ORDERS[BIG] for edge in layer)
U = np.linalg.multi_dot(gates(BIG)[::-1])
K = np.eye(9, dtype=complex)
X = np.array(saved("split_compare")["teams"]["ACEFG"]["positions"])


def test_fronts_and_cuts():
    data = geometry.read()
    cal = data["calibration"]
    answer = geometry.run()
    assert answer == saved("end_map")
    assert answer["contacts"] == CONTACTS
    assert answer["layers"] == [sorted(x) for x in ORDERS[BIG]]
    assert set(data["end_addresses"]) == set(ENDS)
    assert set(cal["filters"]) == set("FEH")
    assert set(cal["writes_between_visits"].values()) == {5}
    graph = nx.Graph([tuple(e) for e in CONTACTS])
    smallest = 1
    for i, j in permutations(ENDS, 2):
        exact_yes = [
            abs(np.linalg.matrix_power(U, t)[BIG.index(j), BIG.index(i)]) ** 2
            for t in range(1, 7)
        ]
        first = answer["first"][i + j]
        assert all(v == 0 for v in exact_yes[: first - 1])
        smallest = min(smallest, exact_yes[first - 1])
        observed = np.array(cal["direct"][i + j]) / cal["attempts"]
        assert max(abs(observed - exact_yes)) < 0.0015
        assert first + answer["first"][j + i] - 1 == nx.shortest_path_length(
            graph, i, j
        )
    assert smallest == 1 / 256
    # Enumerate complete orders and push the set of reachable ends forward.
    trials = set()
    matches = set()
    for seq in permutations(CONTACTS):
        key = tuple(tuple(s for s in seq if i in s) for i in BIG)
        if key in trials:
            continue
        trials.add(key)
        levels = dict.fromkeys(BIG, 0)
        groups = {}
        for edge in seq:
            a, b = edge
            n = max(levels[a], levels[b]) + 1
            levels[a] = levels[b] = n
            groups.setdefault(n, []).append(edge)
        reached = {i: set(i) & set(ENDS) for i in BIG}
        arrivals = {}
        for t in range(1, 6):
            for a, b in seq:
                reached[a] = reached[b] = reached[a] | reached[b]
            for j in ENDS:
                for i in reached[j] - {j}:
                    arrivals.setdefault(i + j, t)
        if arrivals == answer["first"]:
            matches.add(tuple(tuple(sorted(groups[i])) for i in sorted(groups)))
    assert len(trials) == 432 and len(matches) == 3
    assert matches == {tuple(map(tuple, seq)) for seq in answer["possible_orders"]}
    # Even an arbitrary string of tests confined to the ends at each cut
    # cannot distinguish these conjugations, which fix every end vector.
    assert abs(U[1, 0]) ** 2 == pytest.approx(0.5)
    for prefix in [["BC"], ["BC", "CD"]]:
        change = K.copy()
        for i, j in prefix:
            col = K[BIG.index(i)] - K[BIG.index(j)]
            change = (K - (1 + 1j) / 2 * np.outer(col, col)) @ change
        alt = change @ U @ change.conj().T
        assert any(
            np.array_equal(geometry.repeat(p), alt)
            for p in answer["possible_orders"]
            if len(p) == 4
        )
        for i in ENDS:
            j = BIG.index(i)
            np.testing.assert_array_equal(change[:, j], K[:, j])
        assert abs(alt[1, 0]) ** 2 == pytest.approx(0.25)
    broken = deepcopy(cal)
    broken["writes_between_visits"] = dict.fromkeys(ENDS, 4)
    with pytest.raises(ValueError, match="cut"):
        geometry.build(broken)
    broken = deepcopy(cal)
    broken["direct"]["AF"] = [0] * 6
    with pytest.raises(ValueError, match="first arrival"):
        geometry.build(broken)


def test_minimal_angles():
    data = geometry.read()["calibration"]
    reports = {
        s[0]: int(np.argmax(np.array(row) @ np.array([1, -1, 0])))
        for group in saved("split_ports")["reports"].values()
        for s, row in group.items()
        if s[0] in ENDS
    }
    assert reports == {"A": 3, "F": 10, "E": 1, "H": 0, "I": 2}
    assert geometry.learn_ports(data) == {i: reports[i] for i in "FEH"}
    fit = geometry.run()
    graph = nx.Graph([tuple(e) for e in CONTACTS])
    options = []
    # Work directly with edge colours. A global change of their names
    # leaves the Gram matrix invariant. Compare metric tables themselves.
    for labels in product(range(3), repeat=8):
        at = dict(zip(CONTACTS, labels, strict=True))
        if any(
            len({at[e] for e in CONTACTS if i in e}) != graph.degree(i) for i in BIG
        ):
            continue
        x = geometry.integer_chart(graph, at)
        projection = x @ geometry.GRAM @ x.T
        d = np.diag(projection)
        table = tuple(np.round(d + d[:, None] - 2 * projection, 9).flat)
        masks = {
            e
            for e in ENDS
            if at[next(s for s in CONTACTS if e in s)]
            == [3, 1, 10, 0, 2, 8].index(reports[e]) % 3
        }
        options.append((masks, table))
    assert len(options) == 48
    assert len({tab for m, tab in options}) == 8
    for k in [2, 3]:
        for subset in combinations(ENDS, k):
            metrics = {tab for m, tab in options if set(subset) <= m}
            if set(subset) == set("FEH"):
                assert len(metrics) == 1
            else:
                assert len(metrics) >= (3 if k == 2 else 2)
    x = np.array(fit["integer_positions"])
    assert len(set(map(tuple, x))) == 9
    assert round(np.linalg.det(x[[5, 4, 7]] - x[0])) == -2
    measured = X - X[2]
    np.testing.assert_allclose(
        measured @ measured.T, x @ geometry.GRAM @ x.T, rtol=0, atol=1e-12
    )
    for leaf in "FEH":
        partial = deepcopy(data)
        del partial["filters"][leaf]
        with pytest.raises(ValueError, match="port assignment"):
            geometry.build(partial)


def dephase(m, j):
    q = m.copy()
    q[j, :] = q[:, j] = 0
    q[j, j] = m[j, j]
    return q


def move(m, power):
    return power @ m @ power.conj().T


def test_actual_preparations():
    """Propagate correlations forward, independent of the inverse."""
    powers = [np.linalg.matrix_power(U, t) for t in range(41)]

    def prep(i, t):
        return move(np.diag(K[BIG.index(i)]), powers[t])

    v = prep("I", 5)
    cases = [
        prep("A", 0),
        (prep("H", 4) + prep("F", 2) + prep("E", 6)) / 3,
        v,
        dephase(v, 8),
    ]
    np.testing.assert_array_equal(cases[2].diagonal(), cases[3].diagonal())
    data = geometry.read()
    short = data["one_repeat"]
    long = data["single_receiver"]
    assert set(long["yes"]) == set("AI")
    held = saved("end_interior")
    assert held["writes_per_repeat"] == 5
    assert held["addresses"] == saved("ruler_source")["names"]
    plan = saved("end_forecast")
    assert (
        held["forecast_sha256"]
        == digest(tracks.PLAN)
        == "868b1365ba44ea19a97d1d89ee4288e12606bf1d3bb453dab910bdf3ca42152d"
    )
    assert plan["positions"] == geometry.run()["integer_positions"]
    exact_cases = []
    for k, m in enumerate(cases):
        states = [move(m, u) for u in powers]
        actual = np.array([np.diag(x).real for x in states[1:21]])
        exact_cases.append(actual)
        assert (
            np.max(abs(actual - np.array(held["counts"][k]) / held["attempts"]))
            < 0.00065
        )
        for j, frame in enumerate(states[:20]):
            predicted = []
            for label, mode in short["settings"]:
                i = BIG.index(label)
                if mode == "?":
                    prob = move(dephase(frame, i), U)
                else:
                    prob = states[j + (mode == "+")]
                predicted.append(prob[i, i].real)
            np.testing.assert_allclose(
                tracks.immediate(predicted), actual[j], atol=1e-13, rtol=0
            )
            assert (
                max(abs(np.array(short["cases"][k][j]) / short["attempts"] - predicted))
                < 0.00045
            )
        for label in "AI":
            i = BIG.index(label)
            expected = []
            for t, x in enumerate(states):
                expected.append(x[i, i].real)
                for lag in range(1, min(t, 7) + 1):
                    expected.append(
                        move(dephase(states[t - lag], i), powers[lag])[i, i].real
                    )
            assert len(expected) == 300
            observed = np.array(long["yes"][label][k]) / long["attempts"]
            assert max(abs(observed - expected)) < 0.00005
    for estimates in plan["estimates"].values():
        assert np.max(abs(np.array(estimates) / plan["scale"] - exact_cases)) < 0.0007
    a, b = np.array(exact_cases)[2:] @ X
    assert np.linalg.norm(a[0] - b[0]) > 0.092
    assert np.max(np.linalg.norm(a - b, axis=1)) > 0.329


def test_integer_certificates():
    cert = exact.run()
    same(cert, saved("end_certificate"))
    m = 8 * U
    witness = -64 * K - 3 * (m + m.conj().T) + 11j * (m - m.conj().T)
    np.testing.assert_array_equal(witness @ U, U @ witness)
    np.testing.assert_array_equal(
        witness.diagonal(), cert["all_passive"]["site_difference"]
    )
    assert np.trace(witness) == 0
    assert np.linalg.norm(witness.diagonal() @ X) > 1
    for label in ENDS:
        i = BIG.index(label)
        assert witness[i, i] == 0
        rec = cert["individual"][label]
        c = rec["all_times_gap_up_to_six"]["polynomial"]
        d = c[0] * K
        for k in range(1, 5):
            t = np.linalg.matrix_power(m, k)
            d = d + c[2 * k - 1] * (t + t.conj().T) - 1j * c[2 * k] * (t - t.conj().T)
        d /= np.linalg.norm(d)
        assert np.linalg.norm(d @ U - U @ d) < 1e-12
        assert abs(np.trace(d)) < 1e-12 and abs(d[i, i]) < 1e-12
        assert np.linalg.norm(d.diagonal() @ X) > 1e-6
        for lag in range(1, 7):
            assert (
                abs(move(dephase(d, i), np.linalg.matrix_power(U, lag))[i, i]) < 1e-12
            )
        # Direct complex matrix rank check, without modular reduction.
        effects = [K]
        meas = np.diag(K[i])
        for t in range(14):
            for lag in range(min(t, 7) + 1):
                v = np.linalg.matrix_power(U, lag)
                f = move(meas, v.conj().T)
                w = np.linalg.matrix_power(U, t - lag)
                effects.append(move(dephase(f, i) if lag else f, w.conj().T))
            if t in (12, 13):
                table = np.array(effects).reshape(-1, 81)
                assert np.linalg.matrix_rank(table, tol=1e-10) == (
                    77 if t == 12 else 81
                )
                if t == 12:
                    other = [move(np.diag(col), U.conj().T).ravel() for col in X.T]
                    assert (
                        np.linalg.matrix_rank(np.vstack([table, other]), tol=1e-10)
                        == 80
                    )


def test_minimum_ten():
    # On actual freely prepared inputs, delete any six of the
    # fifteen possible questions. Even knowing normalization cannot
    # give the three position means on all mixtures.
    starts = [np.linalg.matrix_power(U, t)[:, 0] for t in range(15)]
    pos = np.array([abs(U @ v) ** 2 @ X for v in starts])
    table = [np.ones(len(starts))]
    for label in ENDS:
        i = BIG.index(label)
        table.append([abs(v[i]) ** 2 for v in starts])
        table.append([abs((U @ v)[i]) ** 2 for v in starts])
        table.append(
            [move(dephase(np.outer(v, v.conj()), i), U)[i, i].real for v in starts]
        )
    a = np.array(table)
    assert np.linalg.matrix_rank(a, tol=1e-11) == 15
    for subset in combinations(range(1, 16), 9):
        rows = a[[0, *subset]]
        assert np.linalg.matrix_rank(
            np.vstack([rows, pos.T]), tol=1e-11
        ) > np.linalg.matrix_rank(rows, tol=1e-11)
    x = X - X[2]
    assert sum(np.linalg.norm(x, axis=1)) < 13.39
    z = tracks.immediate(np.eye(10)) - tracks.immediate(np.zeros(10))
    np.testing.assert_array_equal(abs(z).sum(axis=0), [1, 3, 8, 9, 1, 1, 3, 1, 1])
    assert sum(np.linalg.norm(z @ x, axis=1)) < 15.403


def test_tracks_and_alignment():
    result = tracks.run()
    previous = saved("end_tracks")
    assert result["conditional_sampling_bound"] < 4.3e-21
    for name, record in result["estimates"].items():
        if name != "five":
            assert record["questions"] == 300
            assert (
                record["operator_error_bound"] < 1e-7
                and record["largest_weight_norm"] < 36
            )
            for key in [
                "operator_error_bound",
                "largest_weight_norm",
                "largest_sum_error",
            ]:
                assert (
                    abs(record.pop(key) - previous["estimates"][name].pop(key)) < 1e-7
                )
        assert record["free_singular_values"][2] > 0.0646
        assert record["against_interior"]["position"] < 0.001268
        assert record["against_interior"]["velocity_per_write"] < 0.000146
        for angular in result["motion_comparison"].values():
            assert angular[name]["position"] < 0.000463
            assert angular[name]["velocity_per_write"] < 0.000124
    assert np.sqrt(20) * 15.403 * 0.00045 < 0.0311
    assert np.sqrt(20) * 13.39 * 0.00065 < 0.039
    same(result, previous)


def test_optical_competitors():
    """The two measured maps force opposite orders in the proposed optics."""
    u = X - X[5]
    fa, fe, fh, fi = np.sum(u[[0, 4, 7, 8]] ** 2, axis=1)
    np.testing.assert_allclose(
        [fi, fe, fh], [1, 3 * fa, 2 * fa + fi], rtol=0, atol=1e-12
    )
    assert fa / fi > 25 / 9
    stationary = saved("boundary_ruler")["surveys"][BIG]
    assert stationary["squared_ranges"][5][0] == 3
    for sign in [-1, 1]:
        # g = sign*h on the common plane's perpendicular.
        f = np.array([-1.5, -1, 0])
        i = np.array([7 / 4, -sign, -1.5])
        d = (f - i) @ np.diag([1, 0.75, 0.75]) @ (f - i)
        assert d in [49 / 4, 61 / 4] and d / 3 > 25 / 9
    assert geometry.run()["first"]["FA"] < geometry.run()["first"]["FI"]


def test_echo_inverse():
    # Synthetic expanding and static controls using the independently
    # measured coordinates. No optical duration is in the registration.
    from . import end_echo as echo

    a, e, h, i = np.linalg.norm(X[[0, 4, 7, 8]] - X[5], axis=1)
    for scale in [0, 0.001, 0.1, 0.5, 0.96, 0.99999]:
        k = scale / e

        def pulse(r, k=k):
            return -np.log1p(-k * r) / k if k else r

        ratio = pulse(e) / pulse(a)
        estimates = echo.prediction(ratio - 1e-5, ratio + 1e-5)
        for key, actual in [
            ("expansion_rate_times_T_A", k * pulse(a)),
            ("H_over_A", pulse(h) / pulse(a)),
            ("I_over_A", pulse(i) / pulse(a)),
        ]:
            low, high = estimates[key]
            assert low - 1e-12 <= actual <= high + 1e-12
        assert echo.rate(max(ratio, echo.E)) == pytest.approx(k * pulse(a), abs=2e-13)
    with pytest.raises(ValueError, match="noncontracting"):
        echo.prediction(1.4, 1.7)
    with pytest.raises(ValueError, match="ordered"):
        echo.prediction(2, 1)
