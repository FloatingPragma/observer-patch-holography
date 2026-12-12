"""Independent directed-cut, contact and number-basis checks."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    repair_terms,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.ring_reference import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())
CASES = DATA["by_moved_bits"]


def ring(lowers):
    # Outward sum on each nonroot site is the forward minus the previous link.
    # Fix the additive loop value by zero circulation. No graph inverse.
    f = [0]
    for i in range(1, 6):
        f.append(f[-1] + int(i in (2, 3, 4)) - 3 * int(i in lowers))
    return [e - F(sum(f), 6) for e in f]


def work(readings):
    return sum(x * x for x in readings) * F(1, 36)


def test_ground_and_either_sign():
    assert DATA == m.run() and DATA["rest_energy"] is None
    counts = []
    for key in ("fixed_root_placements", "all_placements"):
        costs = Counter()
        for (left, right), q, w in DATA[key]:
            fields = ring(left) + ring(right) + [q[0]]
            assert q == [3 - 3 * len(left), 3 - 3 * len(right)]
            assert work(fields) == F(w)
            costs[w] += 1
        counts.append(costs)
    assert counts[0] == {"4/9": 4, "7/9": 2}
    assert counts[1] == counts[0] + Counter({"53/72": 4, "35/72": 4, "19/36": 1})
    for key, case in CASES.items():
        assert case["charges"][0] == 3 * (int(key[0]) - int(key[1]))
        for slots, trace, cost in zip(
            case["lower_slots"], case["spoke_thirds"], case["interior"], strict=True
        ):
            p, q, t = map(F, trace)
            steady = (3 * p - 4 * q + 3 * t) / 2
            assert steady == ring(slots)[0]
            assert F(cost) == work(ring(slots)) == F(2, 9) + (steady**2 - 1) / 30
            assert F(cost) - F(2, 9) == F(int(len(slots) != 1), 24)


def test_all_signed_releases_and_controls():
    start = ring([1]) * 2 + [0]
    weights = Counter()
    for terms in product(repair_terms(6, 0), repeat=2):
        labels = {int(x): a for x, a in DATA["initial"].items()}
        field = ElectricField(
            m.EDGES, dict(zip(m.EDGES, start, strict=True)), faces=m.FACES
        )
        key = "".join(str(t.flux // 3) for t in terms)
        weights[key] += F(int(4 * terms[0].amplitude * terms[1].amplitude) ** 2, 16)
        for face, t in zip(m.FACES, terms, strict=True):
            x, y = face[1], face[0]
            assert (t.flux, t.collar[0], t.collar[1], int(2 * t.amplitude)) in [
                (3, 0, 2, 1),
                (3, 1, 2, 1),
                (0, 0, 2, -1),
                (0, 1, 2, -1),
            ]
            actual = next(
                u
                for u in repair_terms(labels[x], labels[y], field.read(x, y))
                if u.collar == t.collar and u.left == t.left
            )
            field.apply_term(x, y, actual)
            labels[x], labels[y] = actual.left, actual.right

        def exchange(x, y):
            t = swap_term(labels[x], labels[y], field.read(x, y))
            field.apply_term(x, y, t)
            labels[x], labels[y] = t.left, t.right

        assert field.enclosed(m.LEFT) == field.enclosed(m.RIGHT) == 0
        exchange(*m.BRIDGE)
        for face in m.FACES:
            exchange(face[0], face[-1])
        record = CASES[key]
        assert [field.enclosed(f) for f in m.FACES] == record["charges"]
        assert all(field.enclosed([i]) == CHARGE_THIRDS[labels[i]] for i in m.SITES)
        assert sorted(labels.values()) == [1, 1, 2, 2, 3, 3, 4, 4, 4, 4, 5, 5]
        for f, trace in zip(m.FACES, record["spoke_thirds"], strict=True):
            assert F(trace[0]) == field.read(f[0], f[1])
        full = [field.read(*e) for e in m.EDGES]
        assert work(full) == F(record["stationary"]) + F(record["radiation"])
        for _ in range(4):
            field.step()
            assert field.read(*m.BRIDGE) == record["charges"][0]
    assert weights == {k: F(1, 4) for k in ("00", "01", "10", "11")}


def test_root_relaxation_keeps_mean_work():
    for bits, after in DATA["relaxed_root"].items():
        before = CASES[bits]
        assert after["charges"] == before["charges"] and after["bridge"] == "1/4"
        assert (
            F(before["stationary"]) - F(after["stationary"])
            == F(after["radiation"])
            == F(1, 24)
        )
        negative = before["charges"].index(-3)
        assert (
            before["interior"][negative] == "19/72"
            and after["interior"][negative] == "2/9"
        )
        assert after["interior"][1 - negative] == "19/72"
        # Oriented 5 to 0. The exchange changes -3/2 to +3/2.
        assert F(before["stationary_thirds"][6 * negative + 5]) == F(-3, 2)
        assert swap_term(5, 4, F(-3, 2)).flux == F(3, 2)


def test_reversal_in_two_number_bases():
    # Translate, rotate, undo each write and contract the two coin records
    # against the native column. Retain every output occupation.
    levels = np.arange(14)
    a = np.diag(np.sqrt(levels[1:]), 1)
    omega = np.sqrt(5)
    turn = 2 * np.arcsin(np.sqrt(6) / 6)
    masks = (1, -1j)

    def arm(key, n):
        c = CASES[key]
        packet = np.array([np.exp(-1j * n * float(F(c["stationary"])) / 3)])
        for circulation in c["turns"]:
            shift = circulation / np.sqrt(6 * 36 * omega)
            u = expm(shift * (a.T - a))
            rotated = np.exp(-1j * turn * levels * n) * u[:, 0]
            packet = np.kron(packet, u.T @ rotated)
        return packet

    for k, c in CASES.items():
        # Before reversal the overlap with vacuum is unchanged by free rotation.
        p = np.prod(
            [
                expm(t / np.sqrt(6 * 36 * omega) * (a.T - a))[0, 0] ** 2
                for t in c["turns"]
            ]
        )
        assert abs(p - c["vacuum_probability"]) < 1e-12
    for signal in ("01", "10"):
        for n, expected in enumerate(DATA["reversal"]["rates"], 1):
            quiet, moved = arm("00", n), arm(signal, n)
            column = repair_terms(6, 0)
            for mask, target in zip(masks, expected, strict=True):
                blank = sum(
                    float(t.amplitude) ** 2 * (moved * mask if t.flux else quiet)
                    for t in column
                )
                assert abs(np.vdot(blank, blank) - target) < 1e-12
                assert (
                    abs((np.vdot(quiet, quiet) + np.vdot(moved, moved)) / 4 - 0.5)
                    < 1e-12
                )
    assert abs(DATA["reversal"]["stationary"] - 1 / 3) < 1e-10
    assert abs(DATA["reversal"]["radiation"] - 1 / 12) < 1e-10
    np.testing.assert_allclose(
        DATA["reversal"]["third_predicted"],
        DATA["reversal"]["rates"][2],
        rtol=0,
        atol=1e-12,
    )
