"""Check the support rules independently of the grouping code."""

from fractions import Fraction as F
from itertools import combinations
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import moving_ten as m


def test_all_rules_and_terminal_window():
    receipt = m.report()
    assert receipt == json.loads(m.OUT.read_text())
    sites, phases = m.route()
    words = m.patterns(len(sites))
    masks = [sum(1 << x for x in slots) for slots in words]
    assert len(set(masks)) == 4024
    trace, _ = m.eliminate(words, phases, 10)
    layers = [sum(1 << j for j, k in enumerate(phases) if k == p) for p in range(7)]
    assert all(not (bits & (bits << 1)) for bits in layers)
    active = [set(range(len(words))) for _ in layers]
    for rules in trace:
        for (phase, a), (scale, count, side, group, left, right) in rules.items():
            i = (phase - side) % 7
            assert a in (left, right)[side]
            assert set(left) == active[i].intersection(group)
            assert set(right) == active[(i + 1) % 7].intersection(group)
            # Flip arbitrary singly occupied bonds on the original
            # bit string. All and only the compact results are in group.
            z = masks[a]
            single = layers[i] & (z ^ (z >> 1))
            assert single.bit_count() == count
            expected = set()
            bits = single
            while True:
                out = z ^ bits ^ (bits << 1)
                if out.bit_length() - (out & -out).bit_length() < 10:
                    expected.add(out)
                if not bits:
                    break
                bits = (bits - 1) & single
            assert expected == {masks[b] for b in group}
            if left and right:
                for b in left + right:
                    single &= ~(z ^ masks[b])
                assert single and scale == 7
            else:
                assert scale == 2
        for i, a in rules:
            active[i].remove(a)
    assert not any(active)
    # Every starting cut, including the actual pre-A release. The old
    # 17-stop weights line up inside the first 20-stop certificate.
    rows = receipt["weights_by_next_matching"]
    assert list(rows) == list("ABCDEFG")
    assert rows["A"] == [0, *receipt["quarter_weights"], 0, 0]
    assert list(map(sum, rows.values())) == [1294, 1304, 1388, 1398, 1314, 1304, 1294]
    envelope = list(map(max, zip(*rows.values(), strict=True)))
    assert envelope == [49] + [84] * 7 + [94] * 4 + [84] * 7 + [49]
    assert F(receipt["known_phase_floor"]) == F(2, 699)
    assert F(receipt["envelope_floor"]) == F(2, 825)
    assert F(receipt["uniform_floor"]) == F(1, 470)
    w = receipt["quarter_weights"]
    assert sum(w) == 1294 and max(sum(w[i::7]) for i in range(7)) == 262
    assert (1 - 4 / sum(w)) ** 2500 < 0.00044


def test_interference_and_boundary_control():
    # Local two-site comparison including a coherent interference challenge.
    w2 = F(11, 14) ** 2 + F(1, 6) ** 2
    assert (F(157, 200) * (1 - w2 / 6)) ** 2 > F(24, 49)
    for tag in (1, 4, 5):
        for e in range(-6, 7):
            s = Sector([(0, 1)], {0: 0, 1: tag}, [e])
            if np.max(abs(np.array(s.fluxes))) > 6:
                continue
            U = expm(-1j * s._generator([0]))
            P = np.diag([1, 0])
            cost = P + U.conj().T @ P @ U
            # Tight lower bound including every relative phase.
            assert 2 / 7 < np.linalg.eigvalsh(cost)[0] < 0.31
    sites, phases = m.route()
    assert sites[445:447] == [1557806145, 1557806147]
    assert phases[445] == 2
    phases[445] = -1  # idle C at the sole doorway
    words = m.patterns(len(sites))
    controls = {j for j, x in enumerate(words) if min(x) >= 446}
    assert len(controls) == 10
    trace, _ = m.eliminate(words, phases, 8)
    assert all(not any(a in controls for _, a in rules) for rules in trace)


def test_blind_control():
    # B†(BB†)⁻¹ B on the local equal neutral order. Verify on a
    # small space with the incidence matrix of the actual erasure.
    for k in (1, 2):
        M = 9
        full = list(combinations(range(M), k))
        erased = list(combinations(range(M), k - 1))
        B = np.array([[int(set(a) <= set(b)) for b in full] for a in erased])
        H = B.T @ np.linalg.solve(B @ B.T, B)
        R = np.eye(len(full)) - 2 * H
        u = np.array([max(b) <= k for b in full]) / np.sqrt(k + 1)
        p = 2 / M if k == 1 else (4 - 6 / (M - 1)) / (M - 2)
        np.testing.assert_allclose(
            (R @ u)[u > 0], (1 - 2 * p) * u[u > 0], atol=1e-14, rtol=0
        )
        for i in range(M - 1):
            swap = [
                full.index(
                    tuple(
                        sorted(i + 1 if j == i else i if j == i + 1 else j for j in b)
                    )
                )
                for b in full
            ]
            np.testing.assert_allclose(R[swap], R[:, swap], atol=1e-14, rtol=0)
    control = m.dark_control()
    assert F(control["N"]) > F(1765, 100000)
    assert F(control["P"]) > F(3511, 100000)
