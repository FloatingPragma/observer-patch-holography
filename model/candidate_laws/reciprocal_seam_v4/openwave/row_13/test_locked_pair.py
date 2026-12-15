"""Check the free pair against native evolutions and bound the seven residuals."""

import json

from flint import arb, ctx
import numpy as np

from . import locked_pair as m, work_cycle


def test_two_charge_evolution():
    # Every symmetric position basis vector, including both possible active meetings.
    times = np.array([1, 0, 1, 0, 1])
    for second, b in ((5, 1 / 36), (1, -1 / 108)):
        path, trial = work_cycle.sector(second)
        x, y = np.array(
            [
                sorted(
                    path.index(i) for i, v in zip(trial.owners, word, strict=True) if v
                )
                for word in trial.words
            ]
        ).T
        u = np.arange(36).reshape(6, 6)
        for k in u[np.triu_indices(6, 1)]:
            a = (u == k).astype(complex)
            v = a[x, y]
            v /= np.linalg.norm(v)
            for n in range(2):
                a = m.visit(a, times, b, n)
                native = trial.evolve(n + 1, v) * np.exp(1j * (n + 1) * 5 / 108)
                np.testing.assert_allclose(
                    native, a[x, y] / np.linalg.norm(v != 0), rtol=0, atol=1e-13
                )


def test_all_mode_edges_and_held_initial_price():
    _, times, _ = m.w.chart()
    for b in (1 / 36, -1 / 108):
        for n in range(m.T):
            j = np.flatnonzero(m.enrolled(times) == n)
            active = (
                np.sqrt(2)
                * m.hops(b)[1]
                * np.linalg.norm(m.window(j + 1) - m.window(j))
            )
            x = np.arange(len(times) + 1)

            def pair(cut):
                return np.array([m.mode(times, b, d, cut) for d in (2, 4)])

            a = pair(n)
            assert not np.any(a[:, j, j + 1])
            for i in range(2):
                np.testing.assert_allclose(
                    np.sum(abs(a[i]) ** 2, axis=1), m.window(x) ** 2, rtol=0, atol=1e-15
                )
                assert not np.any(np.triu(a[i], 11))
                for k in range(2):
                    # Flipping left-place parity reverses these row coherences.
                    dot = np.sum(a[i, j].conj() * a[k, j + 1], axis=1)
                    assert max(abs(dot)) < 1e-15
            assert max(abs(np.sum(a[0].conj() * a[1], axis=1))) < 1e-15
            residual = pair(n + 1) - np.array(
                [m.visit(q, m.enrolled(times), b, n) for q in a]
            )
            flat = residual.reshape(2, -1)
            np.testing.assert_allclose(
                flat @ flat.T.conj(), active**2 * np.eye(2), rtol=0, atol=1e-15
            )
        z = -np.exp(-1j * 7 * b * np.array([2, 4]))
        np.testing.assert_allclose(
            pair(7), z[:, None, None] * pair(0), rtol=0, atol=1e-12
        )


def test_certified_sine_cost_and_spectral_window():
    _, times, _ = m.w.chart()
    with ctx.workdps(50):
        length = m.RIGHT - m.LEFT
        a = [arb(0)] * m.LEFT + [
            (arb(2) / length).sqrt() * (arb.pi() * j / length).sin()
            for j in range(length + 1)
        ]
        g = arb.pi() / 4
        # sin(r)/r decreases on (0,pi), so sqrt(2) s <= 1.
        assert (g * g + arb(1) / 72**2).sqrt() < arb.pi()
        cost = sum(
            sum(
                (a[j] - a[j + 1]) * (a[j] - a[j + 1])
                for j in range(m.LEFT, m.RIGHT)
                if times[j] == n
            ).sqrt()
            for n in range(7)
        )
        assert cost < arb("0.01658")
        assert (18 * cost) ** 2 < arb(".09")
        assert (cost / (2 * (arb(1) / 40).sin())) ** 2 < arb(".111")


def test_receipt():
    row = m.read()
    receipt = json.loads(m.OUT.read_bytes())
    for field in ("manifest", "active_ends", "gap_ceiling_per_slot"):
        assert row[field] == receipt[field]
    assert max(row["gap_ceiling_per_slot"]) == 10
    for key in ("CL", "CC"):
        for name, value in row[key].items():
            ref = receipt[key][name]
            if isinstance(value, dict):
                assert value.keys() == ref.keys()
                for tag, val in value.items():
                    assert abs(val - ref[tag]) < 2e-9
            else:
                assert abs(value - ref) < 2e-9
        p = row[key]["beyond_10_at_70"]
        assert p["coherent"] < 5e-6 and p["parity_flip"] > 0.46
    bit = row["CL"]["layout_bit_at_28"]
    assert bit["observed"] > 0.13 and bit["reversed_phase"] < 0.019


def test_gap_from_waiting_electric_pulse():
    # Infer the short-branch angle from holder 2967's raw hits, without the
    # fitted price. Keep the Level 202 shapes, mask and seven writes fixed.
    pulse = json.loads((m.OUT.parents[1] / "row_23/idle_work.json").read_text())
    assert pulse["path"][0] == 2967 and pulse["dose_in_nines"][:4] == [-1, 0, 1, 2]
    receipt = json.loads(m.OUT.read_bytes())
    _, times, _ = m.w.chart()
    for name, b, change, allowance in (
        ("CL", 1 / 36, 3, 0.000133),
        ("CC", -1 / 108, -1, 0.000045),
    ):
        p, q = (m.mode(times, b, d, 0) for d in (2, 4))
        keep = np.imag(p.conj() * q) > 1e-12
        for row in pulse["rows"][:2]:
            minus, blank, plus, twice = row["end_after_three"][:4]
            theta = np.arccos(((twice - minus) / (plus - blank) - 1) / 2)
            delta = 2 * m.T * change * theta / (2 * 9 * 3)
            assert 2 * m.T * abs(change) * 0.00017 / 54 < allowance
            assert abs(delta - receipt[name]["relative_angle"]) < 1e-10
            hit = np.sum(abs(p[keep] + np.exp(-4j * delta) * q[keep]) ** 2) / 2
            bit = receipt[name]["layout_bit_at_28"]
            assert abs(hit - bit["ideal"]) < 2e-9
            assert abs(hit - bit["observed"]) < 0.0001
