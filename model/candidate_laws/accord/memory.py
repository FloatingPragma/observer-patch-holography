"""Repeated Accord admissions. Sum over both answers without resetting the source.

The two-state reduction is checked as an equality of quantum instruments on
each entire stationary subspace. No observation of the branch in mid-run.
"""

import json
from math import pi, log, ceil, floor
import numpy as np
from scipy.stats import binom
from model.candidate_laws.common.cell import oriented_cell_frames, PAULI

if __package__:
    from .encounter import swap, star, HERE
else:
    from encounter import swap, star, HERE


def directions():
    n = np.asarray(oriented_cell_frames()[0], float).T
    n /= np.linalg.norm(n, axis=1)[:, None]
    np.testing.assert_allclose(n.T @ n, 4 * np.eye(3), atol=1e-13)
    return n


def instrument(m, g, axes, duration):
    # Exact one-up restriction of the Hamiltonian in passive.py.
    d = 2 ** (m + 1)
    h = m * np.eye(d) - sum(swap(m + 1, 0, i) for i in range(1, m + 1)).toarray()
    x, _, z = PAULI
    free = np.kron(h, np.eye(2)) + np.kron(np.eye(d), np.eye(2) - x)
    operators = []
    for v in axes:
        q = np.kron(np.einsum("i,ijk->jk", v, PAULI), np.eye(d // 2))
        e, u = np.linalg.eigh(free + g / 2 * (np.eye(2 * d) - np.kron(q, z)))
        # Input index 0 means up/down. Project onto Y=-1,+1.
        iso = (u * np.exp(-1j * duration * e)) @ u[::2].conj().T
        operators.append(
            [(iso[::2] - 1j * s * iso[1::2]) / np.sqrt(2) for s in (-1, 1)]
        )
    kraus = np.array(operators)
    np.testing.assert_allclose(
        (kraus.conj().transpose(0, 1, 3, 2) @ kraus).sum(axis=1),
        np.broadcast_to(np.eye(d), (len(axes), d, d)),
        atol=1e-12,
    )
    return kraus


def reduce(kraus, j):
    # Verify the averaged adjoint on each whole projector, including across
    # the two sectors. This suffices even if the input is not isotropic.
    bases = [star(4, j, upper)[0] for upper in (True, False)]
    P = np.array([a @ a.T for a in bases])
    joint = P.sum(axis=0)
    transition = np.zeros((2, 2, 2))
    errors = []
    single_axis = []
    for y in range(2):
        A = kraus[:, y]
        for t, p in enumerate(P):
            E = A.conj().transpose(0, 2, 1) @ p @ A
            B = joint @ E.mean(axis=0) @ joint
            for s, base in enumerate(bases):
                transition[y, s, t] = np.linalg.norm(
                    base.T @ A.conj().transpose(0, 2, 1) @ bases[t]
                ) ** 2 / (len(A) * base.shape[1])
            diff = joint @ E[0] @ joint - np.einsum("i,ijk->jk", transition[y, :, t], P)
            single_axis.append(float(np.linalg.norm(diff, 2)))
            errors.append(
                float(
                    np.linalg.norm(
                        B - np.einsum("i,ijk->jk", transition[y, :, t], P), 2
                    )
                )
            )
    np.testing.assert_allclose(transition.sum(axis=(0, 2)), 1, rtol=0, atol=1e-12)
    assert max(errors) < 1e-11
    return transition, max(errors), max(single_axis)


def assess(M):
    # Couple to frozen-branch Bernoulli draws until a sector change. A fixed
    # threshold reader sees only the number of positive answers. Bracket
    # the error even when the changes are correlated with the answer.
    p = M[1].sum(axis=1)
    flip = np.array([M[:, s, 1 - s].sum() for s in range(2)])
    gap = abs(p[1] - p[0])
    # Fixed design. Frozen reference Hoeffding error <= .005 on either side.
    N = ceil(2 * log(200) / gap**2)
    threshold = floor(p.mean() * N)
    frozen = np.array(
        [
            binom.cdf(threshold, N, q) if q > p.mean() else binom.sf(threshold, N, q)
            for q in p
        ]
    )
    risk = -np.expm1(N * np.log1p(-flip))
    return dict(
        p=p.tolist(),
        flip=flip.tolist(),
        N=N,
        threshold=threshold,
        frozen_error=frozen.tolist(),
        flip_bound=risk.tolist(),
        error_bound=np.minimum(1, frozen + risk).tolist(),
        hoeffding_bound=np.minimum(1, 0.005 + N * flip).tolist(),
        separation_remaining=float((1 - flip.sum()) ** N),
    )


def main():
    axes = directions()
    rows = []
    for length, g in [(2 * pi, g) for g in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)] + [
        (pi, 0.125),
        (2 * pi + 0.01, 0.125),
    ]:
        K = instrument(4, g, axes, length)
        for j in (1, 2):
            M, err, one = reduce(K, j)
            reading = assess(M)
            n = 2 * j + 1
            rate = (reading["p"][1] - reading["p"][0]) / n / g**2
            pred = -pi / (3 * (n * n - 4))
            print(
                round(length, 4),
                g,
                j,
                round(rate, 6),
                reading["N"],
                max(reading["error_bound"]),
                max(reading["flip"]),
                flush=True,
            )
            rows.append(
                dict(
                    T=length,
                    g=g,
                    j=j,
                    instrument=M.tolist(),
                    max_residual=err,
                    single_axis_residual=one,
                    per_energy=rate,
                    weak_limit=pred,
                    **reading,
                )
            )
    return dict(axes=axes.tolist(), rows=rows)


if __name__ == "__main__":
    HERE.joinpath("memory.json").write_text(
        json.dumps(main(), indent=2, allow_nan=False) + "\n"
    )
