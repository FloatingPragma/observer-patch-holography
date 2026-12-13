"""Independent rotations on all one-load components and exact occupancy bounds."""

import json
from copy import deepcopy
from itertools import permutations
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam_v4.openwave.row_04 import (
    island_proof as proof,
)
from model.candidate_laws.reciprocal_seam_v4.openwave.row_04 import islands as lab

DOC = json.loads(Path(lab.__file__).with_suffix(".json").read_bytes())


def test_source_and_controls():
    assert lab.read() == DOC
    raw = DOC["source"]
    assert raw["owners"] == 1310720 and raw["trees"] == 468
    assert raw["one_load"] == [
        [2, -3, 14],
        [2, 0, 12],
        [2, 1, 35],
        [3, -3, 3],
        [3, 0, 1],
        [3, 1, 3],
    ]
    cases = raw["neutral"] + raw["charged"]
    owners = [x["owner"] for nodes in cases for x in nodes]
    assert len(set(owners)) == len(owners) == 143
    # Alter a peer ballot on a participating edge or its write.
    for column in ("peer_ballot", "electric"):
        bad = deepcopy(cases[0])
        k = bad[0]["neighbors"].index(bad[1]["owner"])
        bad[0][column][k] = 0 if column == "peer_ballot" else 1
        with pytest.raises(AssertionError):
            lab.decode(bad)


def independent(n, origin, charge, rate=pi / 4):
    """Position-only propagator. A displaced charge writes every intervening cut."""
    h = charge**2 * np.abs(np.arange(n) - origin) / 108
    gates = []
    for j in range(n - 1):
        diff = np.eye(n)[j] - np.eye(n)[j + 1]
        gates.append(expm(-1j * (np.diag(h) + rate * np.outer(diff, diff))))
    return gates


def test_calibration_and_unannounced_late_stops():
    proof.main()
    u = DOC["unit"]
    for key, trial in DOC["charged_profiles"].items():
        n, start, q = map(int, key.split(":"))
        gates = independent(n, start, q)
        sweep = np.linalg.multi_dot(gates[::-1]) if n > 2 else gates[0]
        power = np.eye(n)
        for a in trial["initial"]:
            np.testing.assert_allclose(
                abs(power.T) ** 2, np.asarray(a) / u, atol=5.1e-10, rtol=0
            )
            power = sweep @ power
        old = np.linalg.matrix_power(sweep, DOC["late_start"] // (n - 1) - 1)
        for later in trial["late"]:
            now = sweep @ old
            # The ignored first-sweep record destroys all cross-location terms.
            marked = (abs(old) ** 2) @ (abs(sweep[:, start]) ** 2)
            compare = np.array(
                [abs(now[:, start]) ** 2, marked, abs((sweep @ now)[:, start]) ** 2]
            )
            np.testing.assert_allclose(
                compare, np.asarray(later) / u, atol=5.1e-10, rtol=0
            )
            old = now
    # Exact Gaussian integer amplitudes on the neutral paths, denominator 2^t.
    for n in (2, 3):
        for i in range(n):
            x = [int(i == j) for j in range(n)]
            for t, row in enumerate(DOC["profiles"][f"{n}-{i}"]["initial"]):
                assert [int(a.real) ** 2 + int(a.imag) ** 2 for a in x] == [
                    v * 2**t for v in row
                ]
                j = t % (n - 1)
                a, b = x[j : j + 2]
                x = [2 * z for z in x]
                x[j : j + 2] = [
                    (1 - 1j) * a + (1 + 1j) * b,
                    (1 + 1j) * a + (1 - 1j) * b,
                ]


def test_effective_rank_and_one_blind_direction():
    # An exact rank assumption in a perturbed calibration would be false.
    g = independent(2, 0, 0)[0]
    gate = np.diag([1, np.exp(1j * 0.002)]) @ g
    banks = []
    for op in (g, gate):
        t = [abs(np.linalg.matrix_power(op, k).T) ** 2 for k in range(8)]
        banks.append(np.array(t))
        gram = np.block(
            [[t[b - a] if b >= a else t[a - b].T for b in range(8)] for a in range(8)]
        )
        assert np.linalg.matrix_rank(gram, tol=1e-11) == len(banks) + 2
    assert np.max(abs(banks[0] - banks[1])) < proof.ERR
    with pytest.raises(ValueError):
        proof.pivots([[0, 1], [1, 0]])
    assert proof.pivots([[-2, 0], [0, 1]], signed=True) == [1]


def test_every_offset_private_colour_and_return_formula():
    seen = set()
    for nodes in DOC["source"]["neutral"] + DOC["source"]["charged"]:
        path, i = lab.decode(nodes)
        q = sum(node["electric"][6] for node in nodes)
        n = len(path)
        if (n, i, q) in seen:
            continue
        seen.add((n, i, q))
        labels = {-3: (5,), 0: (4,), 1: (1, 2, 3)}[q]
        p = n - 1
        for label in labels:
            sector = lab.Sector(
                list(zip(path[:-1], path[1:], strict=True)),
                {j: label if j == path[i] else 0 for j in path},
                [0] * p,
            )
            ix = np.argsort(
                [path.index(sector.owners[w.index(label)]) for w in sector.words]
            )
            reference = independent(n, i, q)
            for t, active in enumerate(sector.layers):
                native = expm(-1j * sector._generator(active))[np.ix_(ix, ix)]
                # Equality of complex amplitudes protects superposed answers too.
                np.testing.assert_allclose(native, reference[t], rtol=0, atol=1e-14)
            w = np.hypot(pi / 4, q * q / 216)
            hop = (pi / 4 * np.sin(w) / w) ** 2
            assert hop > 0.4996
            for offset in range(p):
                step = np.eye(n)
                for h in range(p):
                    step = reference[(offset + h) % p] @ step
                degree = np.array([1, 1] if n == 2 else [1, 2, 1])
                np.testing.assert_allclose(
                    abs(np.diag(step)) ** 2, (1 - hop) ** degree, atol=1e-14, rtol=0
                )
    assert len(seen) == 12


def test_branching_path_and_nonpersistent_controls():
    # A branched, biased sector outside the census. Each priority is tried.
    edges = [(10, 11), (10, 12), (10, 13)]
    writes = [-2, 0, 4]
    for order in permutations(range(3)):
        s = lab.Sector(
            [edges[i] for i in order],
            {10: 0, 11: 5, 12: 0, 13: 0},
            [writes[i] for i in order],
        )
        for j, w in enumerate(s.words):
            prob = 1.0
            for k, (a, b) in enumerate(s.edges):
                if s.owners[w.index(5)] in (a, b):
                    f = s.fluxes[j][k]
                    shifted = s.fluxes[s.swaps[k, j]][k]
                    omega = np.hypot(pi / 4, (f * f - shifted * shifted) / 216)
                    prob *= 1 - (pi / 4 * np.sin(omega) / omega) ** 2
            assert 0 < prob < 1
            assert abs(abs(s.evolve(3, np.eye(4)[j])[j]) ** 2 - prob) < 1e-12
    # One filled seat, no origin information after a sharp mark on the pair.
    half = independent(2, 0, 0)[0]
    np.testing.assert_allclose(abs(half) ** 2, 0.5, atol=1e-14)
    # A frozen single has no sweep-age contrast. A full swap has no mark contrast.
    for rate in (0, pi / 2):
        x = independent(2, 0, 0, rate)[0][:, 0]
        assert abs(1 - np.sum(abs(x) ** 4)) < 1e-14
    # Positive motion at an arbitrarily small rate need not meet the numeric floor.
    assert max(abs(np.cos(2 * pi / 4000 * np.arange(1000, 1016)))) < 0.025


def test_one_receiver_after_arbitrary_wait():
    for key in ["2", "3", *DOC["charged_profiles"]]:
        n, start, q = (int(key), 0, 0) if len(key) == 1 else map(int, key.split(":"))
        a = independent(n, start, q)
        u = a[-1] @ a[0] if n == 3 else a[0]
        for t in (1, 153, 2055):
            p = np.array([abs(np.linalg.matrix_power(u, t + k)) ** 2 for k in range(9)])
            b = abs(u) ** 2
            for i in range(n):
                gap = p[1:, :, i] - p[:-1, :, i]
                copied = p[1:, :, i] - (p[:-1] @ b)[:, :, i]
                assert abs(gap).max(axis=0).min() > 0.113
                assert abs(copied).max(axis=0).min() > 0.074
                for j in range(i):
                    assert abs(p[:-1, :, i] - p[:-1, :, j]).max(axis=0).min() > 0.148
            d = np.arange(n) - (n - 1) / 2
            gap = p[:-1] @ d
            assert abs(gap).max(axis=0).min() > 0.1 * np.linalg.norm(d)
