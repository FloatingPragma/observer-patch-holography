"""Independent small-sphere checks on a conservative analytic certificate."""

import json

import numpy as np

from . import bound, small


def test_all_partial_gates_against_direct_covariance():
    log, _, J, ij = small.source()
    edges, degree, radius = bound.geometry(np.asarray(log["faces"]))
    assert edges == ij.tolist()
    mx, mp = bound.means(J, edges, degree)
    vx, vp, vr = map(float, bound.variances(degree, radius, bound.Q(1, 3), len(J)))
    n = len(degree)
    area = np.sqrt(np.array(degree) / 6)
    identity = np.eye(n)
    B = (identity[ij[:, 0]] - identity[ij[:, 1]]) / area
    mean = np.zeros(2 * n)
    G = 1.5 * np.eye(2 * n)
    maxima = np.zeros(2)
    count = 0
    for row in J:
        layers = (
            [(b, 0, "edge") for b in B]
            + [(b, j, "kick") for b, j in zip(B, row) if j]
            + [(b, 0, "rate") for b in identity]
            + [(b, 0, "edge") for b in B]
        )
        for b, j, kind in layers:
            count += 1
            rate = kind == "rate"
            src, dst = (
                (slice(n, None), slice(0, n)) if rate else (slice(0, n), slice(n, None))
            )
            shear = np.eye(2 * n)
            if kind != "kick":
                assert b @ G[src, src] @ b + (1.5 if rate else 3) <= vr
                shear[dst, src] = (1 / 3 if rate else -1 / 6) * np.outer(b, b)
            mean = shear @ mean
            mean[dst] += j * b
            G = shear @ G @ shear.T
            if kind != "kick":
                G[dst, dst] += (1 / 6 if rate else 1 / 12) * np.outer(b, b)
            maxima = np.maximum(maxima, np.max(abs(mean.reshape(2, n) / area), axis=1))
            assert np.max(np.diag(G)[:n]) <= vx and np.max(np.diag(G)[n:]) <= vp
    assert count == 454
    np.testing.assert_equal(np.ceil(maxima - 1e-12), [mx, mp])


def test_full_small_tape():
    report = small.audit()
    saved = json.loads((small.HERE / "results.json").read_text())["two_levels"]
    assert report["sha256"] == saved["sha256"]
    assert report["flagged"] == report["trials"] == 64
    assert report["reset_count"] == 2175 and report["tail_bins"] == 5
    assert report["gate_error"] < 1e-12
    observation = report["signed_rate"]
    assert (
        observation["finite"] + 5 * observation["finite_se"]
        < observation["ideal_binned"]
    )
    assert observation["ideal_binned"] > 0.99


def test_certificate_and_timeout(monkeypatch):
    row = bound.witness("0")
    assert row["qubits_per_corner"] == 13
    assert row["trace_norm_upper"] < 2**-32 < row["previous_qubit_bound"]
    assert row["finite_flag_or_tail_upper"] < 2**-32
    assert row["archive_tail_bins"] == 0
    uniform = bound.uniform(0)
    assert uniform["qubits_per_corner"] == 26 and uniform["ideal_tail_upper"] <= 2**-64
    monkeypatch.setattr(bound, "HORIZON", 5)
    assert bound.witness("0") == dict(address="0", timeout=True, passes=6)


def test_uniform_table_and_saved_paths():
    table = json.loads((small.HERE / "results.json").read_text())
    assert len(table["paths"]) == 6
    for row in table["paths"] + table["any_path_through_horizon"]:
        assert row["trace_norm_upper"] < 2**-32 and row["ideal_tail_upper"] < 2**-64
        assert (
            row["finite_flag_or_tail_upper"] < 2**-32
            and row["bound_at_two_levels"] == 2
        )
    assert sum(r["naive_split_ties"] for r in table["paths"]) == 20
    assert (
        max(r["first_rate"]["finite_expectation_error_upper"] for r in table["paths"])
        < 0.000123
    )
    assert max(r["qubits_per_corner"] for r in table["any_path_through_horizon"]) == 32
