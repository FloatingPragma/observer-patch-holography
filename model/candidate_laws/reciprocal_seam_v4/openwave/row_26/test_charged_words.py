"""Independent local record checks, including detector order and charge balance."""

import json
from math import cos, hypot, log, pi
from itertools import product

import networkx as nx
import numpy as np
from scipy.linalg import expm

from . import charged_words as c
from .history_check import compare

DATA = json.loads(c.OUT.read_bytes())


def test_replay_and_compensating_bridge():
    compare(
        c.read(),
        DATA,
        (
            "temporal",
            "spatial",
            "odd",
            "colour_hits",
            "action",
            "from_hits",
            "transfers",
            "probabilities",
            "log_eight_deficit",
            "error_multiplier",
            "response_per_radian",
        ),
    )
    source = c.relays.source
    meta = json.loads((source.RUNS / "manifest.json").read_bytes())
    chart = DATA["chart"]
    record = next(
        r for r in meta["runs"] if r["archive_sha256"] == chart["archive_sha256"]
    )
    with np.load(source.RUNS / record["archive"]) as z:
        ports, _ = source.native_inputs(z["neighbors"], z["reverse"], z["primary_rows"])
    graph = nx.Graph((i, j) for i, row in enumerate(ports) for _, j in row)
    assert frozenset((483, 482)) in {frozenset(edge) for edge in nx.bridges(graph)}
    phi = c.relays.POTENTIAL[4]
    field = {(i, j): phi.get(i, 0) - phi.get(j, 0) for i in graph for j in graph[i]}
    assert field[483, 482] == 6
    field[483, 482], field[482, 483] = 5, -5
    assert [sum(field[i, j] for j in graph[i]) for i in (481, 483, 480, 482)] == [
        1,
        0,
        1,
        1,
    ]
    for row in DATA["separate_releases"]:
        first, last = row["oriented_link"]
        assert field[first, last] == row["fields"][0]


def test_all_six_labels_and_both_readers():
    g = pi / 4
    for rec in DATA["separate_releases"]:
        a, b = rec["fields"]
        d = (a * a - b * b) / 216
        mu = g + (a * a + b * b) / 216
        w = hypot(g, d)
        ref = np.eye(6) / 6
        h = np.kron(np.eye(3), [[mu + d, -g], [-g, mu - d]])
        u = expm(-1j * h)
        left = np.diag([1, 0] * 3)
        clocks = [np.linalg.matrix_power(u, n) for n in range(3)]
        weights = np.asarray(rec["probabilities"]) / c.UNIT
        assert min(weights) > 0 and abs(sum(weights) - 1) < 2e-12
        # Equality of effects controls all coherent inputs, including colour changes.
        pooled = sum(
            r * v.conj().T @ left @ v for r, v in zip(weights, clocks, strict=True)
        )
        expected = 0.5 * np.eye(6) + d / (2 * w * w) * (h - mu * np.eye(6))
        assert np.linalg.norm(pooled - expected) < 2e-12
        assert np.linalg.norm(h @ pooled - pooled @ h) < 3e-12
        assert 2 * w * w / d < (39 if a == 4 else 267)
        # Terminal records on independent copies. Resolve the colour if present.
        signal = np.outer([3, 1j, 4, -2j, 0, 1], [3, -1j, 4, 2j, 0, 1]) / 31
        for k, sign in ((0, 1), (1, -1)):
            change = 0
            for weight, v in zip(weights, clocks, strict=True):

                def word(r):
                    return (v @ r @ v.conj().T).diagonal().real.reshape(3, 2)

                def bulk(r):
                    joint = word(r)
                    return np.r_[joint[:, k], sum(joint[:, 1 - k])]

                assert abs(word(ref) - 1 / 6).max() < 1e-14
                change -= weight * (bulk(signal) - bulk(ref)) @ np.log(bulk(ref))
            gain = sign * log(3) * d / (2 * w * w)
            assert abs(change - gain * np.vdot(h, signal - ref).real) < 2e-12
        p, q = np.array(rec["transfers"]) / c.UNIT
        assert 0 < p < 0.5 and rec["log_eight_deficit"] > 0
        for u1, u2 in product(
            [p - 1.001e-6, p + 1.001e-6], [q - 1.001e-6, q + 1.001e-6]
        ):
            value = u2 / (2 * u1) - 1
            assert -1 < value < 0 and abs(value - cos(2 * w)) < 3.1e-6
        cases = list(rec["records"].values())
        assert len({str(v["temporal"]) for v in cases}) == 1
        first, second, phase = cases
        assert (second["action"] - first["action"]) / c.UNIT > 1.36
        assert (second["colour_hits"][1] - first["colour_hits"][1]) / c.UNIT > 0.005
        assert phase["odd"] == c.UNIT // 2
        assert all(abs(r["action"] - r["from_hits"]) <= 1 for r in cases)


def test_equal_price_odd_alphabet_refinement():
    # One both label, or pair the other letters into adjacent blocks of two.
    for dim in range(2, 10):
        simple = np.array([2, dim - 1, dim - 1])
        assert (np.ptp(simple) == 0) == (dim == 3)
        if dim % 2:
            m = (dim - 1) // 2
            assert 1 + 2 * m == dim
            assert (
                abs(
                    2 * m * log((dim - m) / m) / (dim * dim - 1)
                    - log((dim + 1) / (dim - 1)) / (dim + 1)
                )
                < 1e-14
            )
