"""Opening-sector, full-release and recorded reading checks for the impulse."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups.impulse import (
    pulse,
)

g = pulse.g
HERE = Path(__file__).parent
DATA = json.loads((HERE / "pulse.json").read_text())


def test_uncorrected_source_orders():
    # Enumerate every spectator word and signed order on an asymmetric pilot.
    rng = np.random.default_rng(1126)
    D, Y = rng.normal(scale=0.02, size=(2, 8, 4, 6, 4, 6))
    phases = rng.normal(scale=0.08, size=(4, 6, 4, 6))
    F = np.exp(-0.003 * g.Q**2)
    words = np.array(list(product(range(6), repeat=4)))
    for single in [True, False]:
        z, dz = pulse.visibility(phases, g.Q, F, D, Y, single)
        for n, b, j in [(1, 3, 0), (4, 0, 1), (7, 2, 5)]:
            f = F[b] if single else F[b] ** 3
            jump = sum(
                phases[a, words[:, a], b, j - 1]
                - phases[a, words[:, a], b, (j + 1 - int(single)) % 6]
                for a in range(4)
            )
            np.testing.assert_allclose(
                z[n, b, j], f * np.exp(1j * n * jump).mean(), atol=1e-15
            )
            total = np.zeros(2)
            for a, i in product(range(4), range(6)):
                beta = (
                    n * (jump[words[:, a] == (i - 1) % 6] + jump[words[:, a] == i]) / 2
                )
                x = g.Q[a] * g.Q[b] * (D[n, a, i, b, j] - 1j * Y[n, a, i, b, j])
                for sigma, tau in product((-1, 1), repeat=2):
                    phase = beta[:, None] + np.array([0, -np.pi / 2])
                    term = np.exp(-sigma * tau * x - 1j * tau * phase).mean(axis=0)
                    total -= F[a] * f * term.imag / 24
            np.testing.assert_allclose(
                dz[n, b, j], total[0] + 1j * total[1], atol=1e-15
            )


def test_full_release():
    # Two disjoint packets and one shared cyclic field. Shifts commute.
    # Retain all 12 endpoints per packet through the second derivative.
    rng = np.random.default_rng(2607)
    shape = (12, 12, 3)
    psi = np.zeros(shape, complex)
    psi[:6, :6] = rng.normal(size=(6, 6, 3)) + 1j * rng.normal(size=(6, 6, 3))
    psi /= np.linalg.norm(psi)
    writes = rng.integers(-1, 2, size=(2, 12))
    H = np.eye(psi.size) * 3
    through = np.zeros((2, 6))
    for a in range(2):
        view = psi.swapaxes(0, a)
        for j in range(6):
            for k, shift in (((j - 1) % 6, writes[a, j]), (j + 6, writes[a, j + 6])):
                for other, t in product(range(12), range(3)):
                    start = (k, other, t) if a == 0 else (other, k, t)
                    dest = (
                        (j, other, (t + shift) % 3)
                        if a == 0
                        else (other, j, (t + shift) % 3)
                    )
                    s, r = [np.ravel_multi_index(i, shape) for i in (start, dest)]
                    H[s, r] = H[r, s] = -0.5
            x = np.roll(view[(j - 1) % 6], writes[a, j], axis=-1)
            y = np.roll(view[(j + 1) % 6], -writes[a, (j + 1) % 6], axis=-1)
            through[a, j] = 6 * np.vdot(x, y).real
    # Compare with an opening of the same populations and no path coherence.
    rho = np.outer(psi.ravel(), psi.conj().ravel())
    np.fill_diagonal(rho, 0)
    bracket = H @ rho - rho @ H
    raw = np.diag(bracket @ H - H @ bracket).real.reshape(shape)
    zeros = np.zeros((2, 2))
    reported, _ = g.landing(np.zeros_like(through), through, zeros, zeros)
    for a in range(2):
        counts = raw.sum(axis=(1 - a, 2))
        np.testing.assert_allclose(counts[:6], reported[a], atol=1e-15)
        np.testing.assert_allclose(counts[6:], 0, atol=1e-15)


def test_receipts():
    scans = json.loads((HERE.parent / "scans.json").read_text())
    weights = np.array(scans["groups"]["unit"]["fractions"])
    predictions = {
        p["source_copies"]: p["inward"]
        for p in scans["predictions"]
        if p["receiver_copies"] == 1 and p["receiver"] == "unit"
    }
    ramp = json.loads((HERE.parent / "records.json").read_text())
    assert len(DATA["records"]) == 28
    prior = {
        (r["copies"], tuple(r["position"]), r["wait"]): r["inward"]
        for r in ramp["records"]
    }
    changes = []
    for r in DATA["records"]:
        position = r["position"]
        n = r["copies"]
        delta = position @ g.B
        pred = predictions[n] / (delta @ delta)
        assert abs(r["ratio"] - r["inward"] / pred) < 1e-10
        assert 0.99 < r["ratio"] < (1.012 if n == 1 else 1.13)
        assert r["min_single"] < 0 < r["max_single"]
        assert r["min_mobility"] > 0.081
        assert abs(r["control"] / r["inward"] + 1) < 1e-12
        changes.append(abs(r["inward"] / prior[n, tuple(position), r["horizon"]] - 1))
        if n == 1 and position == [64, 0]:
            for kind, x in zip(("max", "min"), DATA["at_64"], strict=True):
                assert x["lag"] == r[kind + "_at"]
                slopes = np.array(x["slopes"])
                np.testing.assert_allclose(slopes.sum(axis=1), 0, atol=1e-20)
                inward = -weights @ slopes @ g.RIM[:, 0]
                assert abs(inward / r[kind + "_single"] - 1) < 1e-10
    assert 0.25 < max(changes) < 0.26
    short = [r for r in DATA["records"] if r["horizon"] == g.TIMES[0]]
    assert (
        max(
            abs(x / r["inward"] - 1)
            for x, r in zip(DATA["coarse_inward"], short, strict=True)
        )
        < 0.00061
    )
    for t, total in zip(g.TIMES, DATA["weight_sums"], strict=True):
        assert abs(total - pulse.integrate(np.ones(t + 1), t)) < 1e-12
