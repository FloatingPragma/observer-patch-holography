"""Infer the contact operators from the others' first two response matrices."""

import numpy as np


def complete(block):
    """The absent address goes last. Every row and column has odd parity."""
    if (
        block.ndim != 2
        or block.shape[0] != block.shape[1]
        or not np.array_equal(block, block.T)
        or not np.isin(block, (0, 1)).all()
    ):
        raise ValueError("Expected a symmetric binary response")
    full = np.pad(block.astype(np.uint8), ((0, 1), (0, 1)))
    full[:-1, -1] = 1 - (block.sum(axis=1) % 2)
    full[-1, :] = 1 - (full.sum(axis=0) % 2)
    return full


def decode(first, second):
    """Return immediate and stored binary Laplacians in the same address order."""
    a, b = complete(first), complete(second)
    if a.shape != b.shape:
        raise ValueError("Mismatched panels")
    eye = np.eye(len(a), dtype=np.uint8)
    fast = a ^ eye
    slow = b ^ eye ^ ((fast @ a) & 1)
    overlap = fast & slow
    np.fill_diagonal(overlap, 0)
    if overlap.any():
        raise ValueError("Conflicting contact types")
    return fast, slow


def forecast(fast, slow, launch, length):
    """Advance a supplied launch using only inferred response operators."""
    old = y = launch
    memory = np.zeros_like(y)
    result = []
    for _ in range(length):
        z = old ^ ((fast @ y ^ slow @ memory) & 1)
        memory ^= y
        old, y = y, z
        result.append(y)
    return np.stack(result)
