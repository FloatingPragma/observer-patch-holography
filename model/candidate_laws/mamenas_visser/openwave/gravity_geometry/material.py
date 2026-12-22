"""Change the sector of the source and independently read the seam generator."""

import numpy as np
from scipy.stats import binom, beta
from scipy.spatial.transform import Rotation
from common import result
from overlap import TURN, TIMES, table, score
from model.candidate_laws.mamenas_visser import candidate as law

X = np.diag([1.0, 0, 0])
Y = np.diag([0.0, 1.0, 0])
ORTH = np.eye(3) - X
SHOTS = 2**27


def same_sector(n, observed):
    half = n // 2
    r = TURN[0]
    joint = np.zeros((2, 2))
    time = 0.0
    for pre in range(half + 1):
        before = np.linalg.matrix_power(r, pre)
        a = before @ Y @ before.T
        b = before @ X @ before.T
        if observed:
            a = X @ a @ X + ORTH @ a @ ORTH
        # BB always positive; the joint rotation conserves the post-midpoint overlap.
        p = float(np.clip((1 - np.trace(a @ b)) / 2, 0, 1))
        wpre = binom.pmf(pre, half, 0.5)
        time += wpre * (pre + half * p)
        for post in range(half + 1):
            after = np.linalg.matrix_power(r, post)
            hits = [
                np.clip(1 - (after @ stock @ after.T)[0, 0], 0, 1) for stock in (a, b)
            ]
            ps, pr = hits
            joint += (
                wpre * binom.pmf(post, half, p) * np.outer([1 - ps, ps], [1 - pr, pr])
            )
    np.testing.assert_allclose(joint.sum(), 1.0, atol=1e-14)
    return joint, time


def remote_bounds(counts):
    hits = int(counts[:, 1].sum())
    total = int(counts.sum())
    risk = 0.01 / (2 * len(TIMES))
    return [
        beta.ppf(risk / 2, hits, total - hits + 1),
        beta.ppf(1 - risk / 2, hits + 1, total - hits),
    ]


def energy(rng):
    projectors = []
    rows = []
    for b, r in enumerate(TURN):
        v = Rotation.from_matrix(r).as_rotvec()
        j = 1j * law.hat(v / np.linalg.norm(v))
        effects = np.stack([(j @ j - j) / 2, np.eye(3) - j @ j, (j @ j + j) / 2])
        np.testing.assert_allclose(effects.sum(axis=0), np.eye(3), atol=1e-14)
        for e in effects:
            np.testing.assert_allclose(r.T @ e @ r, e, rtol=0, atol=2e-14)
        for idx in (0, 2):
            prob = np.maximum(0, [np.trace(e @ effects[idx]).real for e in effects])
            rows.append(
                dict(
                    sector=b,
                    prepared_signed_level=idx - 1,
                    planted_counts=rng.multinomial(65536, prob / prob.sum()).tolist(),
                )
            )
        projectors.append(effects)
    base = np.ones((1, 1))
    for e in projectors:
        base = np.outer(base.ravel(), [np.trace(X @ m).real for m in e])
    base = base.reshape(3, 3)
    banks = []
    for n in (1, 2, 4, 8, 16):
        full = np.zeros((3, 3))
        spin_joint = np.zeros((2, 2))
        for h in range(n + 1):
            probabilities = []
            for b in (0, 1):
                rot = np.linalg.matrix_power(TURN[b], h)
                stock = rot @ X @ rot.T
                probabilities.append([np.trace(stock @ e).real for e in projectors[b]])
            full += binom.pmf(h, n, 0.5) * np.outer(*probabilities)
            # Phase-sensitive polarization read on a separate stock with the same word.
            left, right = [np.linalg.matrix_power(turn, h)[0, 0] ** 2 for turn in TURN]
            spin_joint += binom.pmf(h, n, 0.5) * np.outer(
                [left, 1 - left], [right, 1 - right]
            )
        np.testing.assert_allclose(full, base, atol=2e-14, rtol=0)
        np.testing.assert_allclose(spin_joint, table(n), atol=2e-14, rtol=0)
        banks.append(
            dict(
                bookings=n,
                joint_energy_counts=rng.multinomial(SHOTS, full.ravel())
                .reshape(3, 3)
                .tolist(),
            )
        )
    return dict(
        signs=[-1, 0, 1],
        gap_in_radians=[float(Rotation.from_matrix(v).magnitude()) for v in TURN],
        common_energy_probabilities=base.tolist(),
        planted=rows,
        sampled=banks,
        contrast_at_four_vs_two=float(((table(2) - table(4)) * score(table(4))).sum()),
    )


def run():
    rng = np.random.default_rng(2602719)
    panels = []
    for n in TIMES:
        d, td = same_sector(n, True)
        s, ts = same_sector(n, False)
        dense = rng.multinomial(SHOTS, d.ravel()).reshape(2, 2)
        sparse = rng.multinomial(SHOTS, s.ravel()).reshape(2, 2)
        lo, hi = remote_bounds(dense)
        sl, sh = remote_bounds(sparse)
        panels.append(
            dict(
                bookings=n,
                dense_counts=dense.tolist(),
                sparse_counts=sparse.tolist(),
                sparse_minus_dense_remote=float(s[:, 1].sum() - d[:, 1].sum()),
                simultaneous_remote_99=[float(sl - hi), float(sh - lo)],
                mean_active_clock_bookings_dense_sparse=[float(td), float(ts)],
                signed_at_dense_reference=float(((s - d) * score(d)).sum()),
            )
        )
    return dict(
        same_sector_source="y against x, first triplet, matched number of bookings, physical source interrogation halfway",
        panels=panels,
        spectral_ordinary_candidate=energy(rng),
    )


if __name__ == "__main__":
    result("material", run())
