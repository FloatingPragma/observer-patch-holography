"""Four free stocks at a common receiver, with either four or eight at the source."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release.mesh import (
    B,
    C,
    K,
    U,
    V,
    grids,
    potential,
    propagate,
    window,
)

HERE = Path(__file__).resolve().parent
SITES = np.vstack([np.zeros(2, dtype=int), 6 * U[::2]])
Q = np.array([-3, 1, 1, 1])
RIM = V @ B / 3
ONE = RIM - np.roll(RIM, 1, axis=0)
TWO = np.roll(RIM, -1, axis=0) - np.roll(RIM, 1, axis=0)
AXES = U[:3] @ B
POSITIONS = np.array([[x, 0] for x in (32, 40, 48, 56, 64)] + [[24, 24], [32, 32]])
BASE = 32
TIMES = [int(np.ceil(z * BASE / C)) for z in (4.25, 5)]


def layouts():
    return [
        SITES,
        np.vstack([SITES - 6 * U[0], SITES + 6 * U[0]]),
    ]


def ring_pair(E, d):
    return np.array([[potential(E, x, y + 3 * d) for y in V] for x in V]) / 54


def isolate(E, sites, charge):
    """Infer all isolated phases from the two quadratures along a tree.

    Single and pair changes from word zero determine every other word.
    """
    from itertools import combinations, product

    energies = {
        (i, j): charge[i] * charge[j] * ring_pair(E, sites[j] - sites[i])
        for i, j in combinations(range(len(sites)), 2)
    }

    def energy(w):
        return sum(matrix[w[i], w[j]] for (i, j), matrix in energies.items())

    reference = (0,) * len(sites)
    phases = {reference: 0.0}
    max_jump = 0.0
    worst = 0.0

    def words():
        if len(sites) == 4:
            yield from product(range(6), repeat=4)
            return
        # Doubled bank. Check all single, double and triple changes, plus
        # all-equal and 256 fully supported random challenges.
        for count in (1, 2, 3):
            for subset in combinations(range(len(sites)), count):
                for changes in product(range(1, 6), repeat=count):
                    word = list(reference)
                    for i, value in zip(subset, changes, strict=True):
                        word[i] = value
                    yield tuple(word)
        for k in range(1, 6):
            yield (k,) * len(sites)
        for word in np.random.default_rng(26).integers(1, 6, size=(256, len(sites))):
            yield tuple(word)

    held = 0
    for word in words():
        changes = [i for i, x in enumerate(word) if x]
        if not changes:
            continue
        if len(changes) <= 2:
            parent = list(word)
            parent[changes[-1]] -= 1
            delta = energy(word) - energy(parent)
            max_jump = max(max_jump, abs(delta))
            # Use two unit-coherence openings. The common visibility cancels.
            phases[word] = phases[tuple(parent)] + np.arctan2(
                np.sin(delta), np.cos(delta)
            )
        else:

            def part(indices):
                return phases[
                    tuple(x if i in indices else 0 for i, x in enumerate(word))
                ]

            inferred = sum(part(ij) for ij in combinations(changes, 2)) - (
                len(changes) - 2
            ) * sum(part([i]) for i in changes)
            held += 1
            worst = max(worst, abs(energy(word) - energy(reference) - inferred))
    return dict(
        edges=len(phases) - 1, held=held, largest_step=max_jump, held_phase_error=worst
    )


def differences(pairs, single):
    # ... a i b j, with a,b the ring labels and i,j the owner numbers.
    left = np.roll(pairs, 1, axis=1)
    right = pairs
    first = np.roll(pairs, 1, axis=3)
    last = pairs if single else np.roll(pairs, -1, axis=3)
    return left - right, first - last


def conditional(pairs, single, T):
    """Characteristic functions for the parked receiver, and for a source insertion.

    α/s uses one source edge and all probe positions. β/T uses a probe chord
    and all source positions. Spectators on opposite sides are independent.
    """
    A, P = differences(pairs, single)
    s = np.arange(T, -1, -1)
    base = np.exp(1j * T * P).mean(axis=1)
    parked = base.prod(axis=0)
    beta = (
        np.exp(1j * T * (np.roll(P, 1, axis=1) + P) / 2)
        * (parked / base)[:, None, :, :]
    )
    mid = (np.roll(A, 1, axis=3) + (A if single else np.roll(A, -1, axis=3))) / 2

    def alpha(sl):
        angles = s[sl, None, None, None, None]
        mean = np.exp(1j * angles * A).mean(axis=-1)
        spectators = mean.prod(axis=-1, keepdims=True) / mean
        return np.exp(1j * angles * mid) * spectators[..., None]

    return parked, beta, alpha


def coherence(control, hops):
    modes, weights = (
        ([0, 2, -2], [2 / 3, 1 / 6, 1 / 6]) if control else ([1, -1], [0.5, 0.5])
    )
    # Exact values at multiples of π/3.
    return sum(
        w * [2, 1, -1, -2, -1, 1][(j * hops) % 6] / 2
        for w, j in zip(weights, modes, strict=True)
    )


def readings(pairs, charge, F, D, Y, T, single, control=False, source_h=0.5):
    parked, beta, alpha = conditional(pairs, single, T)
    labels = charge[:, None, None, None] * Q[None, None, :, None]
    # Per rim contact the off-diagonal source work is −h F1 / 6.
    source = source_h * F[: len(charge)] / 3
    visibility = (
        coherence(control, 1) * F[:4] if single else coherence(control, 2) * F[:4] ** 3
    )[:, None]
    w = window((T - np.arange(T + 1)) * C / (2 * BASE))
    out = 0
    for start in range(0, T + 1, 32):
        sl = slice(start, min(start + 32, T + 1))
        x = labels * D[sl]
        y = labels * Y[sl]
        a = alpha(sl)
        kernel = np.sin(y) * (np.sinh(x) * a.real - 1j * np.cosh(x) * a.imag)
        out = out + np.einsum("t,taibj->aibj", w[sl], kernel)
    return visibility * parked, visibility * np.einsum("a,aibj->bj", source, beta * out)


def work(z, k):
    lines = z * np.exp(1j * k @ ONE.T)
    phase = np.exp(1j * np.pi * np.array([0, 1, -1, 2])[:, None, None] * (AXES @ ONE.T))
    raw = 1 - np.einsum("bi,txi->bxt", lines, phase).real / 6
    v = (raw[:, :, 1] - raw[:, :, 2]) / 4
    speed = (2 / 3) * v @ AXES
    a, b, c = ((raw[:, :, 3] - raw[:, :, 0]) / 8).T
    off = (b - c) / np.sqrt(3)
    hessian = np.stack([a, off, off, (2 * b + 2 * c - a) / 3], axis=1).reshape(-1, 2, 2)
    return raw, speed, hessian


def stop(z, dz):
    k = np.zeros((4, 2))
    for _ in range(4):
        raw, v, H = work(z, k)
        assert np.linalg.eigvalsh(H).min() > 0.075
        if np.abs(v).max() < 6e-16:
            break
        k -= np.linalg.solve(H, v[..., None])[..., 0]
    assert np.abs(v).max() < 2e-15
    dv = (dz * np.exp(1j * k @ ONE.T)).imag @ ONE / 6
    dk = -np.linalg.solve(H, dv[..., None])[..., 0]
    return k, dk, H, raw


def landing(z, dz, k, dk):
    through = ((dz + 1j * z * (dk @ TWO.T)) * np.exp(1j * k @ TWO.T)).real
    counts = (
        2 * through - np.roll(through, 1, axis=1) - np.roll(through, -1, axis=1)
    ) / 12
    np.testing.assert_allclose(counts @ RIM, through @ RIM / 12, atol=1e-20, rtol=1e-11)
    return counts, counts @ RIM


def motion(E, kernels, F, source, pos, T, weight):
    q = np.tile(Q, len(source) // 4)
    delta = pos + SITES[None, :, :] - source[:, None, :]
    pairs = np.array([[ring_pair(E, d) for d in row] for row in delta]).transpose(
        0, 2, 1, 3
    )
    pairs *= q[:, None, None, None] * Q[None, None, :, None]
    index = np.array([[kernels[0][tuple(d)] for d in row] for row in delta])
    D, Y = (a[: T + 1, index, :, :].transpose(0, 1, 3, 2, 4) for a in kernels[1:])
    assert not np.any(Y[: int(np.linalg.norm(delta @ B, axis=-1).min() / 2)])
    assert coherence(True, 1) == coherence(False, 1)
    k, dk, H, raw = stop(*readings(pairs, q, F, D, Y, T, True))
    two = readings(
        pairs, q, F, D + np.roll(D, -1, axis=-1), Y + np.roll(Y, -1, axis=-1), T, False
    )
    counts, acc = landing(*two, k, dk)
    changed = readings(
        pairs,
        q,
        F,
        D + np.roll(D, -1, axis=-1),
        Y + np.roll(Y, -1, axis=-1),
        T,
        False,
        control=True,
    )
    _, control = landing(*changed, k, dk)
    n = pos @ B
    radius = np.linalg.norm(n)
    n /= radius
    source_weights = q**2 * F[: len(q)] / 2
    probe_weights = weight * Q**2 * F[:4] ** 3 / 2
    prefactor = np.pi * K**2 / (128 * C)
    pred = prefactor * source_weights.sum() * probe_weights.sum() / radius**2
    vectors = delta @ B
    leading = prefactor * np.einsum(
        "i,j,ijc->c",
        source_weights,
        probe_weights,
        vectors / np.linalg.norm(vectors, axis=-1)[..., None] ** 3,
    )
    inward = -weight @ acc @ n
    return dict(
        copies=len(q) // 4,
        position=pos.tolist(),
        wait=T,
        kicks=k.tolist(),
        kick_slopes=dk.tolist(),
        inverse_inertia=np.einsum("i,ijk->jk", weight**2, H).tolist(),
        rim_work=raw.tolist(),
        landing_slopes=counts.tolist(),
        inward=inward,
        transverse=weight @ acc @ [-n[1], n[0]],
        changed_winding_inward=-weight @ control @ n,
        centre_ratio=inward / pred,
        separated_ratio=inward / (leading @ n),
    )


def measure():
    E, _, coarse, G = grids(1024)
    delta = np.unique(
        np.concatenate(
            [
                (
                    POSITIONS[:, None, None, :]
                    + SITES[None, None, :, :]
                    - a[None, :, None, :]
                ).reshape(-1, 2)
                for a in layouts()
            ]
        ),
        axis=0,
    )
    indices = {tuple(x): i for i, x in enumerate(delta)}

    def run(g, times):
        f, _, (D, Y) = propagate(g, delta, max(times), single=True)
        F = f ** (np.tile(Q, 2) ** 2 / 16)
        raw, v, H = work(0.5 * F[:4, None] * np.ones((1, 6)), np.zeros((4, 2)))
        mass = 1 / H[:, 0, 0]
        np.testing.assert_allclose(mass, 12 / F[:4], atol=1e-13)
        weight = mass / mass.sum()
        boost = weight[:, None, None] * H
        np.testing.assert_allclose(
            boost, np.broadcast_to(np.eye(2) / mass.sum(), boost.shape), atol=1e-15
        )
        records = [
            motion(E, (indices, D, Y), F, source, pos, T, weight)
            for T in times
            for source in layouts()
            for pos in POSITIONS
        ]
        return dict(
            inertia=mass.tolist(),
            sum_mass=mass.sum(),
            blank_work=raw.tolist(),
            records=records,
        )

    data = run(G, TIMES)
    other = run(coarse, TIMES[:1])
    data["coarse_inward"] = [r["inward"] for r in other["records"]]
    data["phase_banks"] = [
        isolate(E, sites, np.tile(Q, len(sites) // 4)) for sites in layouts()
    ]
    return data


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for key, value in x.items():
            verify(value, y[key])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            verify(a, b)
    elif isinstance(x, float):
        np.testing.assert_allclose(x, y, rtol=2e-6, atol=2e-13)
    else:
        assert x == y


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replays require assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        verify(result, json.loads((HERE / "records.json").read_text()))
        print("Verified both inventories, all 28 releases and the changed winding.")
    else:
        print(json.dumps(result, indent=2))
