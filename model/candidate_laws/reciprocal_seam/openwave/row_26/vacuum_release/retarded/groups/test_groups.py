"""Independent sign, spectator and readout checks for the released neutral group."""

import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups import (
    release as g,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "records.json").read_text())


def test_joint_phases():
    """Compare all 6^4 words to the factored phase, including the hop signs."""
    E = g.grids(128)[0]
    centres = g.SITES
    x = 3 * centres[:, None] + g.V
    y = x + 3 * np.array([14, 8])
    pairs = np.array(
        [
            [
                [
                    [p * q * g.potential(E, a, b) / 54 for b in group_b]
                    for q, group_b in zip(g.Q, y, strict=True)
                ]
                for a in group_a
            ]
            for p, group_a in zip(g.Q, x, strict=True)
        ]
    )
    assert abs(pairs.sum()) < 1e-2
    T = 73
    words = np.array(list(product(range(6), repeat=4)))
    for single in [True, False]:
        parked, beta, alpha = g.conditional(pairs, single, T)
        a0 = alpha(slice(16, 17))[0]
        for i, j, k, corner in [(0, 5, 2, 1), (3, 0, 0, 5), (1, 4, 1, 0)]:
            j1, j2 = (j - 1) % 6, j
            l1, l2 = (corner - 1) % 6, (corner + 1 - int(single)) % 6
            probe_jump = sum(
                pairs[a, words[:, a], k, l1] - pairs[a, words[:, a], k, l2]
                for a in range(4)
            )
            source_jump = sum(
                pairs[i, j1, b, words[:, b]] - pairs[i, j2, b, words[:, b]]
                for b in range(4)
            )

            def mid(z, idx, start, end):
                return 0.5 * (z[words[:, idx] == start] + z[words[:, idx] == end])

            assert abs(parked[k, corner] - np.exp(1j * T * probe_jump).mean()) < 1e-14
            assert (
                abs(
                    beta[i, j, k, corner]
                    - np.exp(1j * T * mid(probe_jump, i, j1, j2)).mean()
                )
                < 1e-14
            )
            assert (
                abs(
                    a0[i, j, k, corner]
                    - np.exp(1j * (T - 16) * mid(source_jump, k, l1, l2)).mean()
                )
                < 1e-14
            )


def test_signed_response():
    """Trace both source orders directly on one random nonzero pilot."""
    rng = np.random.default_rng(126)
    T = 120
    step = 19
    pairs = rng.normal(size=(4, 6, 4, 6)) * 0.003
    pilot = rng.normal(size=(2, T + 1, 4, 6, 4, 6)) * 0.01
    for p in pilot:
        p[:step] = 0
        p[step + 1 :] = 0
    F = np.exp(-0.002 * g.Q**2)
    for single in (True, False):
        _, rate = g.readings(pairs, g.Q, F, *pilot, T, single)
        _, beta, alpha = g.conditional(pairs, single, T)
        u = alpha(slice(step, step + 1))[0]
        x, y = pilot[:, step] * (g.Q[:, None, None, None] * g.Q[None, None, :, None])

        # Evaluate the odd-probability commutator with both endpoint
        # signs. A second analyzer at −π/2 reads the imaginary component.
        def commutator(twist):
            signed = 0
            phase = beta * np.exp(1j * twist)
            for sig, tau in product((-1, 1), repeat=2):
                left = u.conj() if sig > 0 else u
                right = phase.conj() if tau > 0 else phase
                signed += np.exp(-sig * tau * (x - 1j * y)) * left * right
            return -signed.imag / 4

        kernel = commutator(0) + 1j * commutator(-np.pi / 2)
        normalized = F / 2 if single else -(F**3) / 2
        predicted = np.einsum("i,ijkl,k->kl", F / 6, kernel, normalized) * g.window(
            (T - step) * g.C / (2 * g.BASE)
        )
        np.testing.assert_allclose(predicted, rate, rtol=1e-11, atol=1e-16)


def test_records_against_local_scans():
    scans = json.loads((HERE / "scans.json").read_text())
    bank = scans["groups"]["unit"]
    assert DATA["sum_mass"] == pytest.approx(bank["mass"], abs=1e-8)
    w = np.array(bank["fractions"])
    coefficients = {
        p["source_copies"]: p["inward"]
        for p in scans["predictions"]
        if p["receiver"] == "unit" and p["receiver_copies"] == 1
    }
    assert len(DATA["records"]) == 28
    for row in DATA["records"]:
        counts = np.array(row["landing_slopes"])
        np.testing.assert_allclose(counts.sum(1), 0, atol=1e-20)
        r = np.array(row["position"]) @ g.B
        radius = np.linalg.norm(r)
        projected = -w @ counts @ g.RIM @ r / radius
        assert abs(projected / row["inward"] - 1) < 1e-9
        assert projected > 0
        ratio = projected * radius**2 / coefficients[row["copies"]]
        assert abs(ratio - row["centre_ratio"]) < 1e-8
        if radius == 64:
            assert abs(ratio - 1) < 0.045
        assert abs(row["changed_winding_inward"] / row["inward"] + 1) < 1e-12
        work = np.asarray(row["rim_work"])
        assert abs(work[:, :, 1] - work[:, :, 2]).max() < 1e-13
        response = (work[:, :, 3] - work[:, :, 0]) / 8
        np.testing.assert_allclose(
            (w**2) @ response,
            np.einsum("ai,ij,aj->a", g.AXES, row["inverse_inertia"], g.AXES),
            rtol=1e-9,
        )
    assert (
        max(
            abs(x / y["inward"] - 1)
            for x, y in zip(DATA["coarse_inward"], DATA["records"][:14], strict=True)
        )
        < 0.0006
    )


def test_phases_and_separation():
    for sites, bank in zip(g.layouts(), DATA["phase_banks"], strict=True):
        n = len(sites)
        assert bank["edges"] == 5 * n + 25 * n * (n - 1) // 2
        assert bank["held_phase_error"] < 1e-13
        assert np.all(np.tile(g.Q, n // 4) @ sites == 0)
        points = (sites[:, None] + g.V / 3) @ g.B
        d = np.linalg.norm(points[:, None, :, None] - points[None, :, None, :], axis=-1)
        assert d[~np.eye(n, dtype=bool)].min() > 2 / np.sqrt(3)


def test_common_pull_survives_only_the_even_readout():
    """Resolve a planted common acceleration after the sign flip.

    The control changes endpoint acceleration coefficients in the detector
    model only. It does not change any propagated signal.
    """
    fraction = np.array(DATA["inertia"]) / DATA["sum_mass"]
    sizes = []
    for row in DATA["records"]:
        n = row["position"] @ g.B
        n /= np.linalg.norm(n)
        z = np.array(row["landing_slopes"])
        for common in (0.0, -1e-12, 1e-12):
            shift = -common * (g.RIM @ n)
            # Sum v_j v_jᵀ is the identity, with sum v_j zero.
            assert abs(shift.sum()) < 1e-26
            banks = np.stack([z + shift, -z + shift])
            readings = -(fraction @ banks) @ g.RIM @ n
            sizes.append(abs(readings.mean() - common))
            assert abs((readings[0] - readings[1]) / 2 - row["inward"]) < 5e-22
    assert max(sizes) < 5e-22


def test_even_the_whole_source_kick_scan_can_agree():
    matched = json.loads((HERE / "matched.json").read_text())
    a, b, c, d, e, f = matched["sources"]
    for row in (e, f):
        assert abs(row["mass"] - 72) < 1e-8
        assert len(set(row["fractions"][1:])) == 1
        assert abs(sum(u["rim"][0] for u in row["records"]) - 2625000000000) < 3
    assert abs(2 * a["mass"] - b["mass"]) < 1e-8
    assert abs(a["receiver"] - b["receiver"]) < 1e-8
    assert c["mass"] == d["mass"] == 80
    assert c["source"] == 3.25 and d["source"] == 4.25

    def work_curves(source):
        return sorted(
            [np.array(entry["kicks"]).tolist() for entry in source["records"]]
        )

    assert work_curves(c) == work_curves(d)
    assert sum(u["rim"][0] for u in c["records"]) == 2750000000000
    for row in matched["comparisons"]:
        ref, half, low, high, symmetric1, symmetric2 = row["slopes"]
        if row["range"] == 64:
            assert abs(symmetric2 / symmetric1 - 121 / 81) < 0.005
        assert abs(half / ref - 0.5) < 1e-12
        expected = next(
            x
            for x in DATA["records"]
            if x["copies"] == 1
            and x["position"] == [row["range"], 0]
            and x["wait"] == row["wait"]
        )
        assert abs(expected["inward"] / ref - 1) < 1e-10
        assert row["parked"] > 0
        assert 1.30 < high / low < 1.36
        if row["range"] == 64:
            assert abs(high / low - 17 / 13) < 0.003
