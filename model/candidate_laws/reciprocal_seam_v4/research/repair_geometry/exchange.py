"""Collective sign of two equal-charge labels. Fixed detector, no reverse evolution."""

from itertools import combinations, product
from math import comb

import numpy as np

from ..free_records.box import cli
from ..common_source.motion import COUNTS
from .camera import sector, gates, inputs
from .geometry import charts


def basis(n):
    # All binary orders with equal populations.
    words = []
    for ones in combinations(range(n), n // 2):
        words.append(tuple(int(i in ones) for i in range(n)))
    return words


def meter(n):
    words = basis(n)
    count = len(words)
    identity = np.eye(count, dtype=int)
    # Twice the sum of all odd projectors.
    total = np.zeros_like(identity)
    for i, j in combinations(range(n), 2):
        perm = []
        for word in words:
            v = list(word)
            v[i], v[j] = v[j], v[i]
            perm.append(words.index(tuple(v)))
        total += identity - identity[perm]
    return total


def tags(n):
    words = basis(n)
    cols = np.zeros((len(words), 2), int)
    for bits in product((0, 1), repeat=n // 2):
        idx = words.index(tuple(z for x in bits for z in (x, 1 - x)))
        cols[idx] = [(-1) ** sum(bits), (-1) ** sum(bits[:-1])]
    np.testing.assert_array_equal(
        meter(n) @ cols, cols * np.array([n * (n + 2) // 4, n * (n + 2) // 4 - 2])
    )
    return cols / np.sqrt(2 ** (n // 2))


def group(words, labels):
    # Group by every other label and the unordered set of tested sites.
    a, b = labels
    mask = (words == a) | (words == b)
    n = int(mask[0].sum())
    assert (mask.sum(axis=1) == n).all()
    template = np.where(mask, a, words) @ (
        6 ** np.arange(words.shape[1] - 1, -1, -1, dtype=np.int64)
    )
    arr = (words[mask].reshape(-1, n) == b).astype(np.int64)
    radix = 2 ** np.arange(n)
    keys = np.array(basis(n)) @ radix
    order = np.empty(2**n, int)
    order[keys] = np.arange(len(keys))
    indexes = np.lexsort((order[arr @ radix], template)).reshape(-1, len(keys))
    assert (template[indexes] == template[indexes[:, 0], None]).all()
    assert ((arr @ radix)[indexes] == keys).all()
    return indexes


def read_sign(v, ids, n):
    z = v[ids].reshape(len(ids), len(ids[0]), -1, v.shape[-1])
    mz = np.einsum("ij,bjkc->bikc", meter(n), z)
    value = np.einsum("bikc,bikc->c", z.conj(), mz).real / (2 * comb(n, 2))
    assert np.allclose(np.sum(abs(z) ** 2, axis=(0, 1, 2)), 1, rtol=0, atol=2e-12)
    return value


def tagged(v, ids, n):
    # Remove the original label names, preserve all other amplitudes.
    # Requires a single initial order in each occupied block and column.
    z = v[ids]
    assert (np.count_nonzero(z, axis=1) <= 1).all()
    y = z.sum(axis=1)
    out = np.zeros((*v.shape, 2), complex)
    for k in range(2):
        out[ids, :, k] = y[:, None, :] * tags(n)[None, :, k, None]
    return out


def trial(row, owners, witness):
    data = sector(row)
    fixed = inputs(row, owners, witness, data)
    ids = group(data[0], (1, 3))
    seed = (fixed[:, 0] + fixed[:, 1]) / np.sqrt(2)
    pair = tagged(seed[:, None], ids, 6)[:, 0, :]
    v = np.column_stack((seed, pair))
    terms = list(gates(row, data))
    phase = np.exp(-1j * (data[3] ** 2).sum(axis=1) / 108)[:, None]
    records = []
    for t in range(max(COUNTS) + 1):
        if t in COUNTS:
            probs = read_sign(v, ids, 6)
            np.testing.assert_allclose(probs, [0.3, 0.4, 1 / 3], atol=3e-12, rtol=0)
            # Every measured charge pattern is compatible with many colour
            # orders. Test the eigenvector equation within every such pattern.
            z = v[ids, 1:]
            residual = np.max(abs(meter(6) @ z - z * [12, 10]))
            assert residual < 1e-12
            first = pair_sign(v, ids, 6)
            records.append(dict(count=t, odd=probs.tolist(), first_pair=first.tolist()))
        if t < max(COUNTS):
            v *= phase
            for j in row["layers"][t % len(row["layers"])]:
                a, b, s = terms[j]
                v = a * v + (b * v)[s]
    return records


def pair_sign(v, ids, n):
    # Compare just the first two tested sites in the terminal site order.
    words = basis(n)
    flip = [words.index((t[1], t[0]) + t[2:]) for t in words]
    x = v[ids]
    return np.sum(abs(x - x[:, flip]) ** 2, axis=tuple(range(x.ndim - 1))) / 4


def read(mounted=False):
    owners, panel, record = charts(mounted)
    return dict(
        manifest_sha256=record["manifest_sha256"],
        layouts=[
            trial(d, owners, w)
            for d, w in zip(record["layouts"], panel["witnesses"], strict=True)
        ],
    )


if __name__ == "__main__":
    cli(read, __file__)
