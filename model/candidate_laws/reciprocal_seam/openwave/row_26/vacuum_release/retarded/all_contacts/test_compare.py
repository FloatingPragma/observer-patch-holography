"""Checks of contact orientation, isolated phase, and release normalization."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.all_contacts import (
    compare as c,
)


def test_isolated_angle_and_edge_translation():
    E, *_ = c.mesh.grids(64)
    _, odd, omega = c.calibration(E, 0.96)
    assert abs(np.linalg.norm(1 - 4 * odd) - 0.96) < 1e-15
    for path in c.SITES:
        x, y, _, z = path

        def resistance(u, v):
            return (
                c.mesh.potential(E, u, u)
                + c.mesh.potential(E, v, v)
                - 2 * c.mesh.potential(E, u, v)
            )

        assert abs(omega - (resistance(x, z) - resistance(x, y)) / 27) < 1e-14
        for a, b in zip(path, path[1:]):
            i, d, s = c.dual(a, b)
            # The midpoint is shared by the two dual face centres.
            np.testing.assert_array_equal(a + b, 3 * (2 * d + c.mesh.U[i]))
            np.testing.assert_array_equal(b - a, s * (c.mesh.V[i] - c.mesh.V[i - 1]))


def test_complex_order_sum_on_outer_edges():
    E, _, _, G = c.mesh.grids(96)
    P = np.array([[7, 0]])
    v, _, omega = c.calibration(E, 0.96)
    centres, settings = c.prepare(P, v, omega)
    T = 29
    *_, (D, Y) = c.mesh.propagate(G, centres, T, single=True)
    phases = c.cross(E, P)
    for e in (0, 2):
        result = c.response(D, Y, phases, T, 4, e, True, np.zeros((1, 2)), settings)
        # Label the four sectors by the original path order for both contacts.
        index, j, sign, _ = settings[e]
        s = T - np.arange(T + 1)
        A = phases[0, :, e, :]
        B = phases[0, :, e + 1, :]
        beta = T * (np.roll(A + B, 1, axis=-1) - A - B) / 2
        eta = (np.roll(A - B, 1, axis=-1) + A - B) / 2
        H = (
            12
            * sign[None, :, None]
            * (D[:, index[0], j, :] - 1j * Y[:, index[0], j, :])
        )
        for case, angle in enumerate((v[:, e] - v[:, e + 1], np.zeros(12))):
            alpha = s[:, None, None] * (eta + angle[:, None])

            def ordered(k):
                z = (
                    sum(
                        np.exp(-a * b * H - 1j * (a * alpha + b * k))
                        for a in (-1, 1)
                        for b in (-1, 1)
                    )
                    / 4
                )
                return (
                    2
                    * np.einsum("t,tij->j", c.mesh.window(s * c.mesh.C / 8), z.imag)
                    / 12
                )

            expected = ordered(beta) - 1j * ordered(beta + np.pi / 2)
            np.testing.assert_allclose(result[case, 0], expected, atol=3e-15, rtol=0)


def test_rest_control_and_equal_work():
    banks = json.loads((c.HERE / "results.json").read_text())
    recoil = json.loads((c.HERE.parent / "release" / "recoil.json").read_text())
    for run, control in zip(banks[0]["runs"][:2], recoil["runs"], strict=True):
        ref = {tuple(z["pos"]): z["ratio"] for z in control["rows"]}
        np.testing.assert_allclose(
            run["ratios"][0],
            [ref[tuple(p)] for p in banks[0]["positions"]],
            rtol=0,
            atol=2e-10,
        )
    for bank in banks:
        np.testing.assert_allclose(
            bank["work_gap"], bank["F1"] / 16, rtol=0, atol=1e-15
        )
        for run in bank["runs"]:
            assert run["smallest_probe_recoil"] > 0.16
            assert min(run["inward_per_work"]["outer_corrected"]) > 0
    first, _, last = banks[0]["runs"]
    assert first["ratios"][1][0] > 0 > last["ratios"][1][0]
    # Full corrected response and the diagnostic dropping the mixed term.
    assert last["ratios"][2][0] > 1.2
    assert abs(last["ratios"][3][0] - 1) < 0.01
    for bank in banks:
        assert abs(bank["runs"][0]["ratios"][2][1] - 1) < 0.005
