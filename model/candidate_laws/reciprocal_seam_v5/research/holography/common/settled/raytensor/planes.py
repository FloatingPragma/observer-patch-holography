"""Conditional strain recovery at a common spatial event. No v5 data are fitted."""

from itertools import combinations_with_replacement
from math import sqrt

import numpy as np

DIM = 3
AXES = np.eye(DIM)
BASIS = np.stack(
    [
        (np.outer(AXES[i], AXES[j]) + np.outer(AXES[j], AXES[i]))
        / (2 if i == j else sqrt(2))
        for i, j in combinations_with_replacement(range(DIM), 2)
    ]
)
FRAMES = np.stack([AXES[:, [(i + 1) % 3, (i + 2) % 3]] for i in range(3)])


def restrictions(frames, strain):
    return frames.transpose(0, 2, 1) @ strain @ frames


def from_lengths(values):
    """Three log-length slopes per plane, along u, v and (u+v)/sqrt(2)."""
    x, y, z = np.asarray(values).T
    h = z - (x + y) / 2
    return np.array([[x, h], [h, y]]).transpose(2, 0, 1)


def operator(frames):
    return np.stack([restrictions(frames, b).ravel() for b in BASIS], axis=1)


def recover(frames, observed, noise=0.0, orientation=0.0):
    """Least squares and a posteriori Frobenius error from total block and frame errors."""
    frames = np.asarray(frames, dtype=float)
    if (
        frames.shape != (3, 3, 2)
        or np.shape(observed) != (3, 2, 2)
        or min(noise, orientation) < 0
    ):
        raise ValueError("need three calibrated frames, blocks and nonnegative errors")
    if np.max(abs(frames.transpose(0, 2, 1) @ frames - np.eye(2))) > 1e-12:
        raise ValueError("each tangent frame must be orthonormal")
    normals = np.cross(frames[:, :, 0], frames[:, :, 1])
    rho = np.max(np.abs(normals @ normals.T - np.eye(3)))
    a = operator(frames)
    c, _res, rank, singular = np.linalg.lstsq(a, np.ravel(observed), rcond=None)
    if rank < 6:
        raise ValueError("insufficient distinct tangent planes")
    strain = np.einsum("i,ijk->jk", c, BASIS)
    beta = 2 * sqrt(3) * orientation
    margin = sqrt(max(0.0, 1 - 4 * rho)) - beta
    bound = (
        (noise + beta * np.linalg.norm(strain)) / margin if margin > 0 else float("inf")
    )
    return (
        strain,
        bound,
        float(singular[-1]),
        float(np.linalg.norm(a @ c - np.ravel(observed))),
    )


if __name__ == "__main__":
    control = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    blocks = restrictions(FRAMES, control)
    print("Ranks", *[np.linalg.matrix_rank(operator(FRAMES[:k])) for k in (1, 2, 3)])
    print("Shear at the third diagonal", (blocks[2] @ np.ones(2)).sum() / 2)
    print("Orthogonal minimum singular value", recover(FRAMES, blocks)[2])
