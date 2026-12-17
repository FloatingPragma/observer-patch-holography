"""Independent checks of the G clock, routes, timing and sign controls."""

from itertools import combinations, pairwise, permutations

import networkx as nx
import numpy as np
import pytest

from . import rail_proper as p
from .test_motion import same, saved
from .test_rail_motion import alternate


def test_repeat():
    out = p.make()
    same(out, saved("rail_proper"))
    assert out["sampling_failure_upper"] < 0.000618
    lo, hi = out["A_echo_units_per_modular_unit"]
    assert 5.4498 < lo < hi < 5.466
    for h in "PQ":
        result = out["panels"][h]
        probe = result["blind"]["one_score"]
        assert probe["next"] > 0.00213 and probe["max_allowance"] < 0.00116
        assert probe["other_ten_miss"] < 6e-10 and probe["phase_chord_error"] < 0.0095
        assert result["circuits"]["minimum_contrast"] > 0.000245
        assert result["alignment"]["nearest_alternative"] > 0.16


def test_independent_dynamics_and_all_zero_windows():
    U = alternate()
    T = [np.linalg.matrix_power(U, k) for k in range(11)]
    t = saved("rail_proper")["panels"]["P"]["circuits"]
    graph = nx.Graph()
    for i, j, *_, stamp in saved("rail_signals")["edges"]:
        graph.add_edge(i, j, stamp=stamp)
    for i, j in permutations(range(11), 2):
        path = nx.shortest_path(graph, i, j)
        stamps = [graph[a][b]["stamp"] for a, b in pairwise(path)]
        first = 1 + sum(x > y for x, y in pairwise(stamps))
        assert first == t["first"][i][j]
        assert len(path) == t["first"][i][j] + t["first"][j][i]
        # Change just one colour at the intermediate cut.
        for n in range(2, len(path) + 1):
            for m in range(1, n):
                ray = T[m][:, i].copy()
                ray[j] *= -1
                alt = T[n - m] @ ray
                signal = abs(T[n][i, i].conj() * (alt[i] - T[n][i, i])) / 2
                if n == len(path) and m == first:
                    assert signal > t["minimum_contrast"]
                else:
                    assert signal < 1e-12


def test_signed_turn_and_ambiguous_control():
    U = alternate()
    T = np.stack([np.linalg.matrix_power(U, k) for k in range(11)])
    raw = saved("rail_interference")
    for h in "PQ":
        row = raw["panels"][h]
        c = np.array(row["calibration"])[:, 3] / raw["unit"]
        q = complex(*np.array(row["withheld"])[:, 3]) / raw["unit"]
        u = T[3][:, 0].copy()
        u[7] *= 1j
        y = T[7][:, 0].conj() * (T[4] @ u)
        assert abs(y @ c - q) < 1e-9
        # Unit response erases the final time by unitarity.
        with pytest.raises(ValueError, match="ambiguous"):
            p.identify(T, 1e-9, np.ones(11), y.sum(), 1e-9)
        # A zero phase response does not identify an intermediate home.
        with pytest.raises(ValueError, match="ambiguous"):
            p.identify(T, 1e-9, c, abs(T[7, :, 0]) ** 2 @ c, 1e-9)
        # The inverse is not a search over the four root-of-unity settings.
        w = np.exp(1.632j)
        u[7] *= w / 1j
        z = T[7][:, 0].conj() * (T[4] @ u)
        (n, m, i, phase), _ = p.identify(T, 1e-9, c, z @ c, 1e-9)
        assert (n, m, i) == (7, 3, 7) and abs(phase - w) < 1e-9


def test_private_order_offsets_and_contrast_failure():
    lag = saved("rail_lags")
    rows = np.array(lag["panels"]["Q"]) / lag["shots"]
    seq = np.arange(11)[::-1]
    q = rows[seq] * ((-1.0) ** seq)[:, None] + seq[:, None] / 7
    recovered, _ = p.dates(q, 0.00027)
    assert np.array_equal(recovered, seq)
    q[0] = 1.0
    with pytest.raises(ValueError, match="Unresolved"):
        p.dates(q, 0.00027)


def test_two_echoes_and_straight_chord_control():
    t = np.arange(11)
    Y = t + 0.125 * (-1.0) ** t
    assert np.all(Y[2:] - Y[:-2] == 2)
    assert len(set(Y[3:] - Y[:-3])) == 2
    shots = saved("rail_proper")["panels"]["Q"]["circuits"]
    coords = np.array(saved("rail_space")["panels"]["Q"]["sites"])
    pairs = list(combinations(range(11), 2))
    stations = np.array([np.eye(11)[i] + np.eye(11)[j] for i, j in pairs])
    length = [np.linalg.norm(coords[i] - coords[j]) for i, j in pairs]
    n = np.array(shots["first"])
    data = np.array([n[i, j] + n[j, i] for i, j in pairs])
    # Even unrestricted individual delays leave an incompatible component.
    M = np.column_stack((stations, length))
    assert np.linalg.norm(M @ np.linalg.lstsq(M, data, rcond=None)[0] - data) > 1
    # The stationarity convention removes the only alternating direction.
    I = np.eye(11)

    def repeats(d):
        return np.diff(I[d:] - I[:-d], axis=0)

    assert np.linalg.matrix_rank(repeats(2)) == 8
    assert np.linalg.matrix_rank(np.vstack((repeats(2), repeats(3)[0]))) == 9
