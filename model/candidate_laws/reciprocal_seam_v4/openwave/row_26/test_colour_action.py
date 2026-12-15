"""Independent joint sign and two-end colour measurements on the angular launch."""

import json
from pathlib import Path

import numpy as np
import sympy as s

from . import colour_action as c


def actual(a, b):
    """Project on odd, then measure each endpoint colour. Keep all trials."""
    r = c.e.r
    amp = np.einsum("xai,a->xi", c.e.f.arms(), np.r_[a, b] / np.sqrt(2))
    banks = {}
    for n in range(1, 12):
        for link in r.m.LAYERS[n % 5]:
            odd = (amp - amp[r.perm(link)]) / 2
            mixed = odd.conj().T @ odd
            signed = sum(r.read(odd[:, None, :], r.m.NAMES.index(x))[0] for x in link)
            banks[link + str(n)] = np.array(
                [
                    [(z * r.operator(p)).sum().real for z in (mixed, signed)]
                    for p in (1 / 6, 1 / 3, 1 / 2)
                ]
            )
        amp = r.step(amp, n, n + 1)
    cd = sum(r.read(amp[:, None, :], i)[0] for i in (2, 3))
    return banks, np.array([(cd * r.operator(p)).sum() for p in (1 / 6, 1 / 3, 1 / 2)])


def test_phase_reversal_and_coherent_control():
    angular = json.loads(Path(__file__).with_name("angular_meter.json").read_text())
    saved = json.loads(c.OUT.read_text())
    a, b = c.angular()
    original = None
    for name, right in (("angular", b), ("reverse", -b), ("parallel", a)):
        banks, cd = actual(a, right)
        if name == "angular":
            original = banks
            np.testing.assert_allclose(angular["cd"], cd, atol=1e-14, rtol=0)
        raw = c.meter(a, right)
        for key, records in banks.items():
            expected = (
                np.array([[1, p] for p in (1 / 6, 1 / 3, 1 / 2)]) @ np.array(raw[key]).T
            )
            np.testing.assert_allclose(records, expected, atol=2e-14, rtol=0)
            if name == "reverse":
                np.testing.assert_allclose(
                    records, original[key] * [1, -1], atol=2e-14, rtol=0
                )
        row = saved["panels"][name]
        measured = 3 * (cd[2] - cd[0])
        assert abs(row["cd_slope"] - measured) < 1e-13
        for j in (0, 1):
            pred = 3 * sum(
                float(s.Rational(v)) * (banks[key][2, j] - banks[key][0, j])
                for key, v in saved["coefficients"][j].items()
            )
            assert abs(row["estimates"][j] - pred) < 1e-13
            if j or name == "parallel":
                assert abs(pred - measured) < 1e-13
            else:
                assert abs(pred - measured) > 0.014


def test_price_selection_and_later_failure():
    saved = json.loads(c.OUT.read_text())
    for weighted in (False, True):
        co = c.derive(weighted)
        assert {n: str(v) for n, v in co.items()} == saved["coefficients"][
            int(weighted)
        ]
        assert co["GI10"] < 0 and all(v > 0 for n, v in co.items() if n != "GI10")
        assert 6 * sum(map(abs, co.values())) < 138
    contacts = c.contacts()
    base, slope = contacts["GH4"][0]
    assert base == s.eye(5) / 6 and slope == s.eye(5) / 2
    u, v = c.e.PILOT[:1, :], c.e.PILOT[1:, :]
    for n, a, b in (("GI5", 1 / 32, 1 / 8), ("GH9", 1 / 128, -1 / 16)):
        m = contacts[n][0][1]
        assert float((u @ m @ u.H)[0].expand()) == a
        assert float((v @ m @ v.H)[0].expand()) == b


def test_local_name_measurements_on_all_inputs():
    # Work in the blank,+,− basis. Each comparison uses matched local bases.
    v = s.eye(3)
    odd = (
        s.eye(9)
        - s.eye(9).extract([3 * j + i for i in range(3) for j in range(3)], range(9))
    ) / 2
    z = s.diag(0, 1, -1)
    kron = s.kronecker_product
    target = odd @ (kron(z, v) + kron(v, z))
    answer = s.zeros(9)
    for q, sign in ((1, 1), (2, -1)):
        a = v[:, 0] @ v[:, q].T
        x = a + a.T
        y = s.I * (a - a.T)
        zero = a @ a.T
        colour = a.T @ a
        answer += sign * (
            (kron(zero, colour) + kron(colour, zero)) / 2
            - (kron(x, x) + kron(y, y)) / 4
        )
    assert answer == target


def test_charged_control_at_actual_GH_visit():
    # Use the full charge-compensating swap, including a possible hop of the tag.
    m = c.e.r.m
    a = m.feature(m.CENTRE) @ m.settings()
    a /= np.linalg.norm(a)
    for row in c.markers():
        tag = row["tag"]
        bank = np.zeros(2)
        for g in (1, 2, 3):
            for h in range(g, 4):
                sct = m.chart(g, h, tag, row["j"])
                left = m.starts(sct, tag, g, h)[0] @ a
                right = m.starts(sct, tag, h, g)[0] @ a
                u = np.column_stack(
                    (
                        (left + right) / np.sqrt(24 if g == h else 12),
                        (left - right) / np.sqrt(6),
                    )
                )
                for n in range(1, 4):
                    u = m.evolve_step(sct, sct.layers[n], u)
                (idx,) = sct.layers[4]
                assert m.PAIRS[idx] == "GH"
                bank += (abs(u - u[sct.swaps[idx]]) ** 2).sum(axis=0) / 4
        assert abs(bank[1] - bank[0] - row["odd_slope"]) < 1e-13
        assert abs((2 * bank[0] + bank[1]) / 3 - row["odd_at_centre"]) < 1e-13
        assert row["odd_at_centre"] > 1 / 3 + 0.01
