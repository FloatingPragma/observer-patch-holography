"""Check the staggered action and its same-stop obstruction on the folded survey."""

import json
import numpy as np

from . import bend_action as b
from . import test_steady_strain as full
from . import slab


def test_forward_control_and_end_blindness():
    vectors = np.eye(6)
    p = np.array([np.outer(v, v) / 2 for v in np.diff(vectors, axis=0)])
    turns = vectors - (1 + 1j) * p
    a, beta = turns[1] @ turns[3], turns[0] @ turns[2] @ turns[4]
    op = beta @ a @ beta
    np.testing.assert_array_equal(op.conj().T[:, 5], b.V)
    np.testing.assert_array_equal((op @ b.V)[:5], 0)
    for phase in (1, 1j):
        # Difference of the normalized outer products.
        x = np.outer(phase * b.V, vectors[0])
        dx = x + x.conj().T
        np.testing.assert_array_equal(dx[1:, 1:], 0)
        np.testing.assert_array_equal((op @ dx @ op.conj().T)[:5, :5], 0)
        qs = []
        for t in range(5):
            scores = [2 * p[0]]
            for j in range(1, 5):
                e = b.edge(j, t)
                u = turns[e]
                scores.append(p[e] + 2 * u.conj().T @ p[2 * j - 1 - e] @ u)
            scores.append(2 * p[4])
            qs.append([np.trace(v @ dx) for v in scores])
            u = (beta, a)[t % 2]
            dx = u @ dx @ u.conj().T
        np.testing.assert_array_equal(qs, phase.real * vectors[1:] / 2)
        data = b.arms(phase)
        np.testing.assert_array_equal(qs[:4], data["score"])
        np.testing.assert_array_equal(data["flow"], phase.real * np.eye(5)[1:] / 2)
        np.testing.assert_array_equal(data["vertex"], phase.real * vectors[2:5] / 2)


def test_reconstruction_and_pulse():
    record = b.report()
    assert record == json.loads(b.OUT.read_text())
    assert record["manifest_sha256"] == slab.MANIFESTS[3]
    steps = b.DISPLACEMENTS
    for name in ("matched", "quadrature"):
        case = record[name]
        for arm in ("plus", "minus"):
            p, q, j, stress = b.reading(case[arm])
            for stress_check, readings in ((True, stress), (False, j)):
                for t, row in enumerate(readings, int(stress_check)):
                    for k, expected in enumerate(row):
                        gains = b.price(k, t, stress=stress_check)
                        assert abs(gains).sum() <= 11
                        assert (p[: len(gains)] * gains).sum() == expected
            np.testing.assert_array_equal(
                np.diff(q, axis=0), -np.diff(np.pad(j[:-1], ((0, 0), (1, 1))), axis=1)
            )
            np.testing.assert_array_equal(np.diff(j, axis=0), -np.diff(stress, axis=1))
        impulses = np.array(case["support_on_material_ab"])
        np.testing.assert_array_equal(
            impulses.sum(1), np.diff(np.array(case["flow"]) @ steps, axis=0)
        )
    flow = np.array(record["matched"]["flow"])[:, :, None] * steps
    # Two local obstructions at 290 and 481, in survey units (a,b).
    alternating = flow[0] - flow[1] + flow[2]
    np.testing.assert_array_equal(
        alternating[:-1] + alternating[1:], [[0.5, -0.5], [0, -1], [-1, 0], [-0.5, 0.5]]
    )
    np.testing.assert_array_equal(
        record["matched"]["support_on_material_ab"][2][4], [0, -0.5]
    )
    # The last edge was held from calibration. Its inverse-length coefficient fails.
    _, (a, _) = slab.pilot()
    assert 0.1624 < (1 / a - a) / 2 < 0.1625


def test_all_colour_operators():
    # Exercise both consecutive orders on every permutation coefficient.
    for first in (0, 1):
        q0, _, _ = full.local(first)
        q1, _, _ = full.local(1 - first)

        def at_site(t):
            d = np.zeros_like(q0)
            for e in range(t, 5, 2):
                d[:, :, e : e + 2] = full.P[:, :, e : e + 1]
            return d

        def current(z, d, t):
            j = -np.diff(z - d, axis=2)
            j[:, :, t::2] = 0
            return j

        d0, d1 = at_site(first), at_site(1 - first)
        vertex = full.pull(q1 - d1, first) - d0
        change = full.pull(current(q1, d1, 1 - first), first) - current(q0, d0, first)
        np.testing.assert_array_equal(change, -np.diff(vertex, axis=2))


def test_inferred_link_gains_and_virtual_work():
    steps = b.DISPLACEMENTS
    positions = np.vstack((np.zeros(2), steps.cumsum(0)))
    # The two directions are related by actual reflection of both live matchings.
    reflection = np.eye(6)[::-1]
    for e in range(5):
        for x in np.eye(6, dtype=complex):
            np.testing.assert_array_equal(
                reflection @ b.turn(x, e), b.turn(reflection @ x, 4 - e)
            )
    q = np.vstack([b.arms(1)["score"], np.eye(6)[5] / 2])
    j = np.array(b.arms(1)["flow"])
    fluxes = np.vstack((j, -j[:, ::-1]))
    moment = np.vstack(
        [np.diff(q @ positions, axis=0), np.diff(q[:, ::-1] @ positions, axis=0)]
    )
    np.testing.assert_array_equal(fluxes @ steps, moment)
    assert np.linalg.matrix_rank(fluxes) == 5

    # Finite summation by parts, with zero terminal settings, checked on
    # every single time shift, vertex shift and link shift on each arm.
    for sign in (1, -1):
        _, q, j, stress = b.reading(b.raw(sign))
        for tau in np.eye(18).reshape(18, 3, 6):
            h = np.diff(np.pad(tau, ((1, 1), (0, 0))), axis=0)
            assert (h * q).sum() + (j[:3] * np.diff(tau, axis=1)).sum() == 0
        for setting in np.eye(66).reshape(66, 3, 11, 2):
            x = setting[:, :6]
            y = setting[:, 6:]
            discount = -np.diff(np.pad(y, ((1, 1), (0, 0), (0, 0))), axis=0)
            work = (discount * steps * j[:, :, None]).sum()
            work -= ((y - x[:, :-1]) * steps * stress[:, :-1, None]).sum()
            work -= ((x[:, 1:] - y) * steps * stress[:, 1:, None]).sum()
            reaction = (
                np.diff(np.pad(steps, ((1, 1), (0, 0))), axis=0) * stress[:, :, None]
            )
            assert work == (reaction * x).sum()


def test_independent_two_plane_probes():
    # Observables tested on the same forward currents, with independently
    # chosen time and displacement fields at both heights.
    _, units = slab.pilot()
    step = b.DISPLACEMENTS * units
    pos = np.vstack([np.zeros(2), step.cumsum(0)])
    arm = b.arms(1)
    p = b.reading(arm["plus"])[0] - b.reading(arm["minus"])[0]
    q = np.array(arm["score"])
    stress = np.vstack([np.zeros(6), arm["vertex"]])
    j = np.array(arm["flow"])
    for lower, upper in (b.HEIGHTS, (-0.5, 0.25)):
        z = np.array([lower, upper])
        weights = np.array([upper, -lower]) / (upper - lower)
        for index in (0, 1):
            # Distinct fields on every sampled position, one height at a time.
            clock, vertex = np.zeros((2, 2, 4, 6))
            flow = np.zeros((2, 4, 5))
            clock[index] = np.arange(24).reshape(4, 6) - 5
            vertex[index, 1:] = np.arange(18).reshape(3, 6) - 12
            flow[index] = np.arange(20).reshape(4, 5) + 2
            price = b.two_planes(clock, vertex, flow, heights=z)
            expected = weights[index] * (
                (clock[index] * q).sum()
                + (vertex[index] * stress).sum()
                + (flow[index] * j).sum()
            )
            np.testing.assert_allclose((p * price).sum(), expected, rtol=0, atol=1e-13)
        for t, centre in ((1, 2), (2, 3)):
            half = np.diff(np.pad(step, ((1, 1), (0, 0))), axis=0)[centre] / 2
            for field, factor in (
                (
                    np.maximum(
                        1 - z[:, None] ** 2 - ((pos - pos[centre]) ** 2).sum(1), 0
                    ),
                    1 + lower * upper,
                ),
                (np.broadcast_to(z[:, None] ** 2, (2, 6)), -lower * upper),
                (np.broadcast_to(z[:, None], (2, 6)), 0),
            ):
                # Apply on the whole pulse at this stop, without selecting a site.
                clock = np.zeros((2, 4, 6))
                clock[:, t, :] = field
                blank = np.zeros_like(clock)
                flow = np.zeros((2, 4, 5))
                w = b.two_planes(clock, blank, flow, heights=z)
                np.testing.assert_allclose(
                    (w * p).sum(), factor / 2, atol=1e-14, rtol=0
                )
                # Hold the midpoints fixed and displace holders on one axis.
                for axis in (0, 1):
                    traction = (
                        clock * np.diff(np.pad(step, ((1, 1), (0, 0))), axis=0)[:, axis]
                    )
                    w = b.two_planes(blank, traction, flow, heights=z)
                    np.testing.assert_allclose(
                        (w * p).sum(), factor * half[axis], atol=1e-14, rtol=0
                    )
