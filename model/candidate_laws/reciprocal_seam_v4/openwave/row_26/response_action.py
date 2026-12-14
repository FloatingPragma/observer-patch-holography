"""Terminal correlations at individual holders, grouped only after readout."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import mechanical_wall as wall, six_radii as six

OUT = Path(__file__).with_suffix(".json")
R = np.eye(6)[:3] + np.eye(6)[::-1][:3]
LABELS = ("uniform", "outer", "middle", "inner", "even_inner")


def signed(z, ray):
    """Stack all six choices of a local reflection on columns of z."""
    op = 2 * np.outer(ray, ray.conj()) - np.eye(3)
    h = z.reshape((3,) * 6 + (-1,))
    return np.array(
        [
            np.moveaxis(np.tensordot(op, h, axes=([1], [i])), 0, i).reshape(z.shape)
            for i in range(6)
        ]
    )


def one_arm(n, layers, turn=wall.turn):
    """Signed-product means, upper block at I/729, then four changes per unit mixture."""
    unit = np.eye(729)
    words = np.eye(729)[:, 3 ** np.arange(5, -1, -1)]
    arms = dict(six.launches())
    src = np.array([arms[name] - arms["dephased"] for name in LABELS[1:]])
    # Diagonal rephasing of all holders commutes with the turns and the
    # preparations. The nine flat rays give identical signed products.
    rays = [*np.eye(3), np.ones(3) / np.sqrt(3)]
    probes = np.array([signed(words, r) for r in rays])
    signs = 2.0 * (wall.WORDS == 0) - 1
    out = []
    for t in range(n + 1):
        # Tracial arm is invariant under every common basis rotation.
        base = signs @ (np.abs(unit) ** 2) @ signs.T / 729
        inserts = np.array([signed(words, r) for r in rays])
        # Re <Z_receiver(n) Z_sender> equals the sequential two-bit mean.
        changed = np.einsum(
            "r,rijab,kba->kij",
            np.array([1, 1, 1, 9]) / 12,
            np.einsum("rixa,rjxb->rijab", inserts.conj(), probes, optimize=True).real,
            src,
        )
        out.append(np.concatenate([base[None], changed]))
        if t < n:
            unit = turn(unit, layers)
            words = turn(words, layers)
            probes = turn(probes.transpose(2, 0, 1, 3), layers).transpose(1, 2, 0, 3)
    return np.swapaxes(np.array(out), 0, 1)


def moments(hits):
    c = (9 * hits - 1) / 8
    b = R @ c @ R.T / 2
    return (b + b.transpose(0, 2, 1)) / 2


def arm(h, k, t=1 / 128):
    return h[0] + (t * h[k] if k else 0)


def chart_matrices(g, p=4):
    # Omit the already conserved sum at positive lags.
    idx = [(0, j) for j in range(3)] + [(n, j) for n in range(1, p + 1) for j in [0, 1]]

    def block(step):
        return np.array(
            [
                [
                    sum(
                        g[abs(a + sgn * b + shift * step), i, j]
                        for sgn in (-1, 1)
                        for shift in (-1, 1)
                    )
                    / 4
                    for b, j in idx
                ]
                for a, i in idx
            ]
        )

    return block(0), block(1)


def propagate(gram, j, horizon):
    seed = np.eye(len(gram))[:, :3]
    x = np.linalg.solve(gram, j)
    a, b = seed, x @ seed
    visible = []
    for _ in range(horizon + 1):
        visible.append(gram[:3] @ a)
        a, b = b, 2 * x @ b - a
    return np.array(visible)


def reduced(h):
    # Fold the two choices on each side only after taking all raw products.
    return R @ ((9 * h - 1) / 8) @ R.T / 2


def chain(g, depth=4):
    gram, j = chart_matrices(g, depth)
    model = propagate(gram, j, len(g) - 1)
    hankel = np.block([[g[i + j] for i in range(depth + 1)] for j in range(depth + 1)])
    return dict(
        least_gram=float(np.linalg.eigvalsh(gram).min()),
        fit_error=float(np.max(abs(model[:-1] - g[:-1]))),
        held_interior=[float(model[-1, 2, 2]), float(g[-1, 2, 2])],
        new_directions=np.linalg.eigvalsh(g[-1] - model[-1]).tolist(),
        hankel_singular=np.linalg.svd(hankel, compute_uv=False).tolist(),
    )


def senses(h):
    g = moments(h)
    rank_bound = np.block([[reduced(h)[i + j] for i in range(5)] for j in range(5)])
    residual = (g[0] + g[2]) / 2 - g[1] @ np.linalg.solve(g[0], g[1])
    return dict(
        early=g[:3].tolist(),
        missing=residual.tolist(),
        directed_singular=np.linalg.svd(rank_bound, compute_uv=False).tolist(),
        predicted=chain(g),
    )


def read():
    chart = json.loads(wall.OUT.read_bytes())["chart"]
    assert chart["holders"] == list(six.PATH) and chart["bridges"] == [True] * 5
    ab = one_arm(10, wall.A + wall.B)
    ba = one_arm(10, wall.B + wall.A)
    assert np.allclose(ab.transpose(0, 1, 3, 2), ba, rtol=0, atol=2e-13)
    tied = one_arm(2, wall.A + wall.B, turn=lambda x, _: x)
    assert np.max(abs(tied - tied[:, :1])) < 1e-12
    # Independent altered turn on the same matchings, no price change.
    switched = one_arm(2, wall.A + wall.B, turn=whole_turn)
    return dict(
        chart=chart,
        reference_sha256=sha256(wall.OUT.read_bytes()).hexdigest(),
        order=list(LABELS),
        denominator=128,
        ab_signed_means_and_slopes=ab.tolist(),
        reverse_order_max_error=float(abs(ab.transpose(0, 1, 3, 2) - ba).max()),
        uniform_early_whole=moments(switched[0]).tolist(),
        uniform_early_wait=moments(tied[0]).tolist(),
        trials={name: senses(arm(ab, k)) for k, name in enumerate(LABELS)},
    )


def whole_turn(x, layers):
    for j in layers:
        x = x[six.SWAP[j]]
    return x


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2, allow_nan=False) + "\n")
