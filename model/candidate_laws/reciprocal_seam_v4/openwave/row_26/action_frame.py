"""Projective comparison of conserved duration responses on one three-repair tree."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from . import member_regions as r

OUT = Path(__file__).with_suffix(".json")
Q = np.array([[1, -1, 0], [1, 1, -2]]).T / np.sqrt([2, 6])
Y = np.array([[0, 1 - 1j], [1 + 1j, 0]]) / np.sqrt(2)
EPS = 1.0e-4


def twins():
    """Opposite orientations, in neutral placement order (0,2,3)."""
    return np.stack([Q @ (np.eye(2) + t * Y) @ Q.T / 2 for t in (0.6, -0.6)])


def distance(k, other):
    """Half the width of the log intensity ratio over common settings."""
    for a in (k, other):
        if (
            a.shape != (2, 2)
            or not np.allclose(a, a.conj().T)
            or np.linalg.eigvalsh(a)[0] <= 0
        ):
            raise ValueError("expected a positive definite two by two form")
    low, high = eigvalsh(k, other)
    return float(np.log(high / low) / 2)


def readings(actions, k):
    return np.einsum("eij,ji->e", actions, k).real


def design(actions):
    return np.column_stack(
        (actions[:, 0, 0].real, actions[:, 1, 1].real, 2 * actions[:, 0, 1].real)
    )


def recover(actions, costs, before, after):
    """For preparation supported on Q, use two vacancy rates on fresh copies."""
    x, y, total = np.linalg.lstsq(design(actions), costs, rcond=None)[0]
    diff = np.sqrt(3) * (before - after)
    z = (total + diff + 1j * (total - diff)) / 2
    return np.array([[x, z], [z.conjugate(), y]])


def vacancy(key, f):
    _, s, gates, _, state = r.md.second.apparatus(key, f)
    rows = np.asarray(s.words)[:, 0] == 0
    results = []
    for turn in (np.eye(len(rows)), gates[0]):
        out = (turn @ state[:, 1:])[rows]
        results.append(np.einsum("ai,bij,aj->b", out, twins(), out.conj()).real)
    return np.stack(results, axis=1)


def panel(key, f):
    sector, cost, _, _ = r.projection(key, f)
    actions = Q.T @ cost @ Q
    total = actions.sum(axis=0)
    frame = np.linalg.inv(total)
    trials = Q.T @ twins() @ Q
    rates = vacancy(key, f)
    np.testing.assert_allclose(
        actions[:, 0, 1].imag, actions[:, 0, 1].real, atol=1.0e-11, rtol=0
    )
    common = readings(actions, trials[0])
    for k, (before, after) in zip(trials, rates, strict=True):
        np.testing.assert_allclose(
            recover(actions, common, before, after), k, atol=1.0e-10, rtol=0
        )

    def pack(x):
        return np.round(np.asarray(x), 9).tolist()

    return total, dict(
        contact_order=[list(edge) for edge in sector.edges],
        contact_eigenvalues=pack(np.linalg.eigvalsh(actions)),
        response_eigenvalues=pack(np.linalg.eigvalsh(total)),
        basis_singular_values=pack(np.linalg.svd(design(actions), compute_uv=False)),
        inverse_frame=dict(real=pack(frame.real), imag=pack(frame.imag)),
        twin_rates=pack(rates),
        common_contacts=pack(common),
        common_total=pack(common.sum()),
        twin_to_frame=pack([distance(k, frame) for k in trials]),
        midpoint_to_frame=pack(distance(np.eye(2) / 2, frame)),
    )


def lower_bound(first, second, eps):
    """Use two basis pilots only, allowing errors on all three sharp costs."""
    x, y = first.diagonal().real
    u, v = second.diagonal().real
    dx, dy = 2.5 * eps, 1.5 * eps
    if eps < 0 or x <= dx or v <= dy:
        raise ValueError("unresolved ratio")
    return max(0.0, float(np.log(((x - dx) * (v - dy)) / ((u + dx) * (y + dy))) / 2))


def report():
    key, homes = r.v.find(r.md.GROUP)
    a, data = panel(key, 0)
    b, control = panel(key, -1)
    return dict(
        group=r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=r.v.o.ci.g.PIN,
        orders_sha256=r.v.o.PIN,
        fields={"0": data, "-1": control},
        ratios=np.round(eigvalsh(b, a), 9).tolist(),
        frame_distance=round(distance(np.linalg.inv(a), np.linalg.inv(b)), 9),
        sharp_error=EPS,
        basis_distance_floor=round(lower_bound(a, b, EPS), 9),
        twin_distance=round(distance(*(Q.T @ twins() @ Q)), 9),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
