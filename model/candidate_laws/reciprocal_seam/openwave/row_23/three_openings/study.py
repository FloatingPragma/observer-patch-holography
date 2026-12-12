"""A positive charge-band test and an inclusive three-opening witness. Run from RER."""

from hashlib import sha256
from fractions import Fraction as Fr
from itertools import combinations
import json
from math import asin, pi, sqrt, log
import sys
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_23.released_onset import (
    prediction as ref,
)
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import (
    acquire as source,
)

CONTACTS = ((1, 3), (10, 11), (25, 66))
RECEIPT = ref.HERE / "records.json"
PIN = "82b5a7fa61678a1aeb1699ff5e298abc8513364dae501f0fdc5f0262a960dfb7"
EPS = 1e-8
FLOOR = 0.90
BITS = np.array([[0, 0], [1, 0], [0, 1], [1, 1]])
PAIRS = list(combinations(range(3), 2))
LO, HI = Fr(1, 20), Fr(2, 25)


def weights():
    # Laurent coefficients of (1-cos(40x)) [D6(x)/13]^32, in integers.
    w = np.array([1], dtype=object)
    for _ in range(32):
        w = np.convolve(w, np.ones(13, dtype=object))
    b = np.zeros(81, dtype=object)
    b[0] = b[-1] = -1
    b[40] = 2
    c = np.convolve(w, b)
    c = np.r_[c[len(c) // 2 :], 0, 0]
    a = c[:-2] - c[2:]
    den = 2 * 13**32
    assert len(a) == 233 and sum(i * z for i, z in enumerate(a, 1)) == 0
    assert Fr(sum(abs(a)), den) < Fr(61, 1000)
    assert (1 - 7 * HI**2) ** 32 > Fr(23, 100)
    return np.array(a / den, dtype=float)


def load(mounted=False):
    _, _, _, _, strict, archive = source.chart(1, mounted)
    assert set(strict) == set(CONTACTS) and all(v == 1 for v in strict.values())
    source.check_operations()
    assert sha256(RECEIPT.read_bytes()).hexdigest() == PIN
    data = json.loads(RECEIPT.read_text())
    assert data["manifest_sha256"] == ref.MANIFEST == source.PINS[0]
    assert data["column_order"][:3] == ["blank_0", "blank_+i", "blank_-i"]
    D = data["divisions"]
    p = {}
    for row in data["arms"]:
        p[tuple(row["owners"]), tuple(row["other_words"])] = (
            np.array(row["counts"])[:, :3] / D
        )
    counts = np.array([[p[c, tuple(bits)] for bits in BITS] for c in CONTACTS])
    return counts.transpose(2, 0, 1, 3), np.array(data["fields"]) / D, archive


def fringes(p):
    return (2 * p[..., 0] - 1) + 1j * (p[..., 2] - p[..., 1])


def masked_phase(matrix):
    return np.stack(
        [
            matrix[..., i, i, None]
            + 2 * matrix[..., i, [j for j in range(3) if j != i]] @ BITS.T
            for i in range(3)
        ],
        axis=-2,
    )


def extract(p):
    z = fringes(p)
    # Absolute orientation of a receiver is irrelevant. Compare to its launch.
    phases = np.unwrap(-np.angle(z), axis=0)
    step = float(np.max(abs(np.diff(phases, axis=0))))
    assert step < 0.2 and np.min(abs(z)) > FLOOR
    phases -= phases[0].copy()
    M = np.zeros((*z.shape[:2], 3))
    for i in range(3):
        M[:, i, i] = phases[:, i, 0]
        M[:, i, [j for j in range(3) if j != i]] = (
            phases[:, i, 1:3] - phases[:, i, :1]
        ) / 2
    return M, float(np.max(abs(phases - masked_phase(M)))), step


def screen(p, L):
    M, res, step = extract(p)
    w = weights()
    block = np.einsum("n,nij->ij", w, M[1 : len(w) + 1])
    err = 2 * asin(2 * sqrt(2) * EPS / FLOOR)
    upper = (np.diag(block) + 0.061 * err + 1e-12) / 0.23
    assert np.all(upper > 0)
    pair_abs = np.array([sqrt(upper[i] * upper[j]) for i, j in PAIRS])
    return dict(
        filtered=block.tolist(),
        minimum_visibility=float(abs(fringes(p)).min()),
        max_step=step,
        max_conditional_residual=res,
        reciprocity_error=float(abs(M - M.swapaxes(-2, -1)).max()),
        band_diagonal_upper=upper.tolist(),
        pair_total_variation_upper=pair_abs.tolist(),
        relative_to_static=(
            pair_abs / np.array([abs(L[i, j]) for i, j in PAIRS])
        ).tolist(),
    )


def plant(p, lam, eta, directions):
    # One extra stable line per direction, transferring weight from the slope.
    M = np.array(directions, float).T @ np.array(directions, float) * eta
    n = np.arange(len(p))
    phase = (np.sin(n * lam) / np.sin(lam) - n)[:, None, None] * M
    loss = (
        (1 - np.cos(n * lam))[:, None, None] * np.diag(M)[None, :, None] / np.sin(lam)
    )
    z = fringes(p) * np.exp(-loss - 1j * masked_phase(phase))
    return np.stack((1 + z.real, 1 - z.imag, 1 + z.imag), axis=-1) / 2


def graph(z, reference):
    # One X or Y measurement and the other two Z reports per copy.
    aligned = np.mean((z * np.exp(1j * masked_phase(reference))).real, axis=-1)
    fidelity = 1 - (3 - float(aligned.sum())) / 2
    cut = np.cos(reference)
    np.fill_diagonal(cut, 1)
    limits = (1 + np.prod(abs(cut), axis=1)) / 2
    return dict(
        stabilizers=aligned.tolist(),
        local_visibility=abs(z.mean(axis=1)).tolist(),
        fidelity_lower=fidelity,
        biseparable_upper=float(max(limits)),
        cut_limits=limits.tolist(),
    )


def run(mounted=False):
    p, E, archive = load(mounted)
    theta, omega, L, _ = ref.calibrate()
    assert min(omega) > 0.36 and 0.05 < min(np.diag(L)) <= max(np.diag(L)) < 0.08
    z = fringes(p)
    expected = np.zeros_like(E)
    expected[1:] = E[:-1].cumsum(axis=0) * theta / 3
    M, _, _ = extract(p)
    predicted_error = float(np.max(abs(M - expected)))
    assert predicted_error < 2e-9
    actual = screen(p, L)
    lam = float(np.diag(L).min())
    eta = 0.01 * min(abs(L[i, j]) for i, j in PAIRS)
    controls = {}
    for label, V in [("one", [[1, 1, 1]]), ("opposite", [[1, 1, 0], [1, -1, 0]])]:
        v = np.array(V)
        assert min(np.linalg.eigvalsh(L - eta * v.T @ v)) > 0
        changed = plant(p, lam, eta, V)
        np.testing.assert_allclose(changed[0], p[0], atol=1e-14, rtol=0)
        altered, _, _ = extract(changed)
        np.testing.assert_allclose(altered[1], M[1], atol=1e-13, rtol=0)
        obs = screen(changed, L)
        delta = np.array(obs["filtered"]) - actual["filtered"]
        gain = (1 - np.cos(40 * lam)) * (
            np.sin(6.5 * lam) / (13 * np.sin(lam / 2))
        ) ** 32
        np.testing.assert_allclose(delta, gain * eta * v.T @ v, rtol=0, atol=1e-12)
        controls[label] = dict(
            direction=V,
            filtered_difference=delta.tolist(),
            peak_blank_change=float(np.max(abs(changed - p))),
            max_pair_matrix_change=float(
                max(np.max(abs(altered[:, i, j] - M[:, i, j])) for i, j in PAIRS)
            ),
        )
    trials = 8192
    cost = 1.5 * sqrt(8 * log(3 / 0.01) / (3 * trials))
    witness = []
    for i, j in PAIRS:
        n = round(pi / (2 * abs(L[i, j])))
        score = graph(z[n], expected[n])
        # Shuffle the other two reports, preserving local observables.
        shuffled = graph(
            np.broadcast_to(z[n].mean(axis=1, keepdims=True), (3, 4)), expected[n]
        )
        marked = z[n].copy()
        marked[2] = 0
        copied = graph(marked, expected[n])
        assert (
            score["fidelity_lower"] - 2 * cost
            > score["biseparable_upper"]
            > max(shuffled["fidelity_lower"], copied["fidelity_lower"])
        )
        witness.append(
            dict(
                pair=[i, j],
                wait=n,
                phase=float(2 * expected[n, i, j]),
                **score,
                shuffled_score=shuffled["fidelity_lower"],
                copied_third_score=copied["fidelity_lower"],
            )
        )
    return dict(
        manifest_sha256=ref.MANIFEST,
        release=source.native.RELEASE,
        archive_sha256=archive,
        release_records_sha256=PIN,
        contacts=CONTACTS,
        pairs=PAIRS,
        phase_per_write=float(theta),
        sharp_matrix_error=predicted_error,
        static=L.tolist(),
        first_optical=float(omega.min()),
        low_band=[float(LO), float(HI)],
        filter_waits=len(weights()),
        l1=float(sum(abs(weights()))),
        eps_per_probability=EPS,
        registered=actual,
        planted=dict(gap=lam, weight=float(eta), **controls),
        shots_per_receiver_per_wait=trials,
        joint_confidence_cost=cost,
        joint=sorted(witness, key=lambda row: row["wait"]),
    )


if __name__ == "__main__":
    print(json.dumps(run("--mounted" in sys.argv), indent=2))
