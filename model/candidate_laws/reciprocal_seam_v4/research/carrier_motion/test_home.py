"""Check against independent two-point gates after the predictions are fixed."""

import itertools
from copy import deepcopy
from math import atanh, pi

import networkx as nx
import numpy as np
import pytest

from . import home_atlas as a
from . import home_clock as c
from . import home_return as r
from . import home_score as s
from .journal_motion import M, order
from .test_motion import same, saved
from .test_patch_transfer import analytic


def test_replay():
    for code, name in [(r, "home_return"), (a, "home_atlas"), (s, "home_score")]:
        same(code.make(), saved(name))


def test_local_gauges_and_full_operator_rank():
    f = analytic()[-1]
    keys = saved("home_checks")["keys"]
    for t, lab in saved("home_replies")["receivers"].items():
        plan = saved("home_return")["receivers"][t]
        rows, bound, rec, proof = r.reconstruct(lab)
        ids = [M.index(j) for j in keys[t]]
        gate = f[np.ix_(ids, ids)]
        if t == "B":
            gate = gate.conj()
        gate = gate * np.exp(-1j * np.angle(gate[0, 0]))
        powers = np.stack(
            [np.linalg.matrix_power(gate, n)[0] for n in range(len(rows))]
        )
        gauge = np.exp(-1j * np.angle(powers[abs(powers).argmax(axis=0), np.arange(9)]))
        gauge[0] = 1
        assert np.all(abs(powers * gauge - rows) < bound + 1e-14)
        assert (
            np.linalg.norm(rec - gauge.conj()[:, None] * gate * gauge)
            < proof["return_bound"]
        )
        labels, mat, _ = r.design(rows, plan["turns"])
        assert len(labels) == 81 and np.linalg.matrix_rank(mat) == 80
        active = np.delete(mat, plan["omit"], axis=0)
        assert np.linalg.svd(active, compute_uv=False)[-1] > 0.0077
        # With one fewer binary question a physical pair separates only
        # on the missing reading, even if all remaining means are exact.
        v = np.linalg.svd(active[:-1])[2][-1]
        h = np.einsum("k,kij->ij", v, np.stack(list(r.gram())))
        for sign in [-1, 1]:
            assert np.linalg.eigvalsh(np.eye(9) / 9 + sign * h / 10).min() > 0
        assert abs(active[:-1] @ v).max() < 1e-13 and abs(active[-1] @ v) > 0.0077
        with pytest.raises(ValueError, match="turn"):
            r.pulse_bound([0] * 5)


def test_clock_alias_and_reference():
    f = analytic()[-1]
    w = np.hypot(pi / 4, 1 / 216)
    exact = {
        "exchange": pi / 4,
        "detuning": 1 / 216,
        "interval": w / atanh(1 / (216 * w)),
    }
    sheets = saved("home_atlas")["receivers"]
    for team, lab in sheets.items():
        clock = lab["clock"]
        assert sorted(clock["residual"].values())[1] > 0.095
        for name, z in exact.items():
            lo, hi = clock["bounds"][name]
            assert lo < z < hi and abs(clock[name] - z) < 5e-8
        assert clock["turn"] * (1 if team == "A" else -1) > 0
        assert abs(clock["transfer"] - abs(f[1, 0]) ** 2) < 4e-13
    # No diagonal phase information remains in the transition matrix.
    g = nx.relabel_nodes(order(f)[0], dict(zip(M, c.LOCAL, strict=True)))
    with pytest.raises(ValueError, match="unique exterior"):
        c.measure(g, abs(f), 1e-7, saved("home_replies")["receivers"]["A"])


def test_overlap_and_stationary_negative_control():
    sheet = saved("home_atlas")
    data = saved("home_score")
    agree = sheet["agreement"]
    assert agree["directed_disagreements"] == [0, 2]
    assert agree["delay"] == 2 and sorted(agree["lags"])[1] > 0.14
    assert agree["station_gap"] < 1.81e-7
    assert abs(agree["clock_ratio"] - 1 / 3) < 1e-9
    assert agree["passage_velocity_gap"] < 1.1e-9
    for row in agree["comparisons"].values():
        assert row["position_gap"] < 1.4e-7 and row["velocity_gap"] < 3e-10
        assert row["frequency_gap"] < 5.6e-8
    for team, lab in data["receivers"].items():
        assert lab["twin_contrast"] > 0.10
        assert max(lab["held_out"].values()) < 4e-8
        assert lab["squared_ranges"] < 9e-6
        report = sheet["receivers"][team]
        assert report["probability_error"] < 0.00016
    assert max(data["stationary_control"]["T"]) < 2e-8
    assert max(data["stationary_control"]["P"]) < 2e-8
    assert min(data["stationary_control"]["X"]) > 0.07869
    # The two stationary launches cannot register the start time.
    x, y = [deepcopy(sheet["receivers"][t]) for t in "AB"]
    for lab in (x, y):
        lab["forecast"]["0"] = lab["forecast"]["6"]
    with pytest.raises(ValueError, match="Ambiguous"):
        a.compare(x, y)


def test_only_one_visit_per_edge():
    u = analytic()
    watch = np.eye(9)
    for before, after in itertools.pairwise(u):
        watch = abs(after @ before.conj().T) ** 2 @ watch
    free = abs(u[-1]) ** 2
    assert np.max(abs(watch - free)) < 1e-13
    assert abs((watch @ watch - abs(u[-1] @ u[-1]) ** 2)[:, 0]).max() > 0.106
    s = saved("home_score")
    assert s["passages"] == np.count_nonzero(free > 1e-16) == 43
    assert s["monitored_gap"] < 2e-8 < s["second_return_control"] - 0.106
    for passage in saved("home_atlas")["agreement"]["passage"]:
        assert abs(passage["probability"] - free[-1, 0]) < 5e-13
        assert passage["least"] > 0.324
        assert np.linalg.norm(np.sum(passage["steps"], axis=0)) > 1.9
