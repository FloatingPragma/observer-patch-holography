"""Independent first histories, exact clock witness, and interval tail check."""

import json
from fractions import Fraction as F
from itertools import permutations
from math import prod

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import event_order as e, return_gain as g, test_return_axes

DATA = json.loads(e.OUT.read_bytes())


def test_independent_axes_at_four_ages():
    samples = ((50,), (13, 50), (26, 42, 50), (26, 42, 42, 50))
    axes = test_return_axes.axes()
    rows = [(1, *axes[h]) for h in samples]
    # Restore the two sqrt(3) factors.
    det = sum(
        (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
        * prod(rows[i][a] for i, a in enumerate(p))
        for p in permutations(range(4))
    )
    assert 3 * det == F(27, 16)
    key, _ = e.r.v.find(e.r.md.GROUP)
    for f, row in DATA["fields"].items():
        all_paths = g.flight(key, int(f))
        assert min(all_paths[h][1] for h in samples) > 0.00048
        for n in range(1, 5):
            total = sum(v for h, (_, _, v) in all_paths.items() if len(h) == n)
            assert np.max(abs(total @ e.r.S)) < 1e-12
            x = e.r.coordinates(e.r.Q.T @ total @ e.r.Q)
            np.testing.assert_allclose(x, row["increments"][n - 1], atol=1e-11, rtol=0)


def test_clock_witness_and_controls():
    live = e.report()
    for k, v in DATA["hidden"].items():
        np.testing.assert_allclose(live["hidden"][k], v, atol=1e-10, rtol=0)
    assert live["homes"] == DATA["homes"]
    assert live["manifest_sha256"] == DATA["manifest_sha256"]
    assert DATA["physical_clock_assignment"] is None
    for f, row in DATA["fields"].items():
        panel = live["fields"][f]
        for name in row.keys() - {"held"}:
            np.testing.assert_allclose(panel[name], row[name], atol=1e-9, rtol=0)
        x = np.array(row["increments"])
        assert np.linalg.svd(x[:4], compute_uv=False)[-1] > 0.00117
        assert np.linalg.norm(x[0, 1:]) == x[0, 0]
        assert min(x[1:, 0] - e.norm(x[1:])) > 0.01
        assert row["interval_2_to_8"] - sum(row["interval_per_step"][1:]) > 0.007
        assert np.max(abs(np.array(row["fitted_ratios"][:3]) - 1.5)) < 1e-10
        assert row["fitted_ratios"][3] < 1.396
        # Exact negative margin of the fourth difference using recorded
        # decimal columns. Measurement error is propagated per increment.
        diff = [
            sum(a * F(str(v)) for a, v in zip([-1, 3, -3, 1], col[1:5], strict=True))
            for col in zip(*row["increments"], strict=True)
        ]
        assert diff[0] < F(-1, 1000)
        assert (diff[0] + F(1, 1000)) ** 2 > sum(v * v for v in diff[1:])
        assert 8 * (2 + 4 * np.sqrt(3)) * DATA["rate_resolution_required"] < 0.000072
        for launch, readings in row["held"].items():
            for k, v in readings.items():
                np.testing.assert_allclose(
                    panel["held"][launch][k], v, atol=1e-10, rtol=0
                )
        a, b = [row["held"]["twin" + s] for s in "AB"]
        assert a["predicted_price"] == b["predicted_price"]
        assert b["first_five"][1] - a["first_five"][1] > 0.0128


def coordinates(w, inds):
    q = acb_mat(
        [
            [1 / arb(2).sqrt(), 1 / arb(6).sqrt()],
            [-1 / arb(2).sqrt(), 1 / arb(6).sqrt()],
            [0, -2 / arb(6).sqrt()],
        ]
    )
    h = q.transpose() * acb_mat([[w[i, j] for j in inds] for i in inds]) * q
    return (
        h.trace().real,
        2 * h[0, 1].real,
        -2 * h[0, 1].imag,
        (h[0, 0] - h[1, 1]).real,
    )


def test_return_recursion_with_intervals():
    # Exact charge rows and interval matrix exponentials. This checks the
    # finite input to the subsequent all-age contraction on each missed mask.
    key, _ = e.r.v.find(e.r.md.GROUP)
    with ctx.workprec(140):
        for f, row in DATA["fields"].items():
            _, s, _, lower, launch = e.r.md.second.apparatus(key, int(f))
            start = [int(idx) for idx in launch[:, 1:].argmax(axis=0)]
            flags = (lower.astype(int) @ (1 << np.arange(6))).tolist()
            assert len(flags) == 60 and [flags[i] for i in start] == [50] * 3
            u = None
            for layer in s.layers:
                h = acb_mat(60, 60)
                for i, flux in enumerate(s.fluxes):
                    h[i, i] = arb(sum(x * x for x in flux)) / 108
                    for k in layer:
                        j = int(s.swaps[k, i])
                        h[i, i] += arb.pi() / 4
                        h[i, j] -= arb.pi() / 4
                gate = (acb(0, -1) * h).exp()
                u = gate if u is None else gate * u
            effect = acb_mat(60, 60)
            for i, val in zip(start, [1, -1, 0], strict=True):
                for j, z in zip(start, [1, -1, 0], strict=True):
                    effect[i, j] = arb(val * z) / 2
            for n, expected in enumerate(row["increments"], 1):
                step = u.conjugate().transpose() * effect * u
                t, x, y, z = coordinates(step, start)
                for v, a in zip((t, x, y, z), expected, strict=True):
                    assert abs(v - arb(str(a))) < arb("1e-11")
                if n > 1:
                    assert (t - z) / 10 - y > arb(".001")
                for i, mi in enumerate(flags):
                    for j, mj in enumerate(flags):
                        effect[i, j] = step[i, j] if mi == mj and mi != 50 else 0
            for mask in set(flags) - {50}:
                t, x, y, z = coordinates(
                    effect, [i for i, m in enumerate(flags) if m == mask]
                )
                assert t > arb(".026")
                assert x * x + y * y + z * z < (arb(".058") * t) ** 2


def test_hidden_direct_arms_and_dual_log():
    # Evaluate both counters directly in the neutral-slot basis.
    key, _ = e.r.v.find(e.r.md.GROUP)
    d = DATA["hidden"]
    odd, even, click, pay = (
        np.zeros((2, e.N)),
        np.zeros((2, e.N)),
        np.zeros(2),
        np.zeros(2),
    )
    for j, f in enumerate(d["field_order"]):
        setup = e.rf.apparatus(key, f)[:3]
        trigger = e.pair.taps(key, f, 5)["24"][5]
        cost = e.r.md.meter(key, f)

        def launch(x, prior):
            k = np.einsum("a,aij->ij", x, e.r.PAULI) / 2
            rho = e.r.Q @ k @ e.r.Q.T + (prior - x[0]) * e.r.pure(e.r.S)
            assert np.linalg.eigvalsh(rho).min() > -1e-12
            assert abs(rho.trace() - prior) < 1e-12
            return rho

        for i, s in enumerate([1, -1]):
            rho = launch(np.array([0.25, 0, 0, 0]) + s * np.array(d["offsets"][j]), 0.5)
            a, b = e.rates(setup, rho)
            odd[i] += a
            even[i] += b
            click[i] += np.trace(trigger @ rho).real
            pay[i] += np.trace(cost @ rho).real
        points = np.cumsum(DATA["fields"][str(f)]["increments"][:5], axis=0)
        freq = [np.trace(trigger @ launch(x, 1)).real for x in points]
        np.testing.assert_allclose(
            np.diff(np.log(freq)), d["known_field_24_log_steps"][j], atol=1e-10, rtol=0
        )
    assert np.max(abs((odd + even)[0] - (odd + even)[1])) < 1e-12
    assert np.max(abs(odd[0] - odd[1])) < 1e-7
    np.testing.assert_allclose(
        odd[0] - odd[1], d["odd_differences"], atol=1e-11, rtol=0
    )
    np.testing.assert_allclose(click, d["unmonitored_24"], atol=1e-11, rtol=0)
    np.testing.assert_allclose(pay, d["unmonitored_action"], atol=1e-11, rtol=0)
    assert click[0] - click[1] > 0.00116 and pay[0] - pay[1] > 0.00162
