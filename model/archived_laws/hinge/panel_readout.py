"""Recover a free Hinge release from one connected four-home prefix."""
import json
from pathlib import Path

import numpy as np

from . import law
from .reversal_readout import eligible_links, reversed_links
from .screen import Screen

PANELS = ((0, 1, 2, 6), (3, 4, 7, 16), (5, 9, 15, 19),
          (8, 11, 12, 17), (10, 13, 14, 18))


def apparatus(labels, rings):
    """Return the public neighbours, an arbitrary settled sign convention and tree sides."""
    s = Screen(0)
    names = np.array(labels)
    rank = {frozenset(map(tuple, ring)): int(i) for i, ring in rings.items()}
    corners = []
    for i in range(s.n_corners):
        h, k = np.nonzero(s.homes == i)
        corners.append(rank[frozenset(zip(names[h], names[s.across[h, k]]))])
    root = corners.index(0)
    h, k = s.sides()
    placed = law.place(s, h, k, np.ones_like(h))
    settled, _, _ = law.settle(s, placed, root=root, rank=corners)
    base = np.zeros((20, 20), dtype=np.int64)
    base[names[s.across], names[:, None]] = settled
    adjacency = np.array([np.flatnonzero(row) for row in base])
    links = names[eligible_links(s, root, corners)]
    return adjacency, base, links


def response(adjacency, signs, steps):
    """Integer response indexed by triplet, receiving home, side, origin."""
    h = np.arange(20)[:, None]
    back = np.array([[list(adjacency[j]).index(i) for j in row]
                     for i, row in enumerate(adjacency)])
    transport = signs[h, adjacency, None]
    words = np.repeat(np.eye(20, dtype=np.int64)[:, None, :], 3, axis=1)
    result = []
    for _ in range(steps):
        raw = 2 * words.sum(axis=1, keepdims=True) - 3 * words
        words = transport * raw[adjacency, back]
        result.append(words)
    return np.stack(result)


def inverse_mod_11(matrix):
    """Left inverse on signed counts from -5 to 5. Verify the identity exactly."""
    n, d = matrix.shape
    augmented = np.column_stack((matrix % 11, np.eye(n, dtype=np.int64)))
    for col in range(d):
        candidates = np.flatnonzero(augmented[col:, col])
        if not len(candidates):
            raise ValueError("Panel does not separate linear inputs modulo eleven")
        pivot = col + candidates[0]
        augmented[[col, pivot]] = augmented[[pivot, col]]
        row = augmented[col] * pow(int(augmented[col, col]), -1, 11) % 11
        augmented = (augmented - augmented[:, col, None] * row) % 11
        augmented[col] = row
    inverse = augmented[:d, d:]
    assert np.array_equal(inverse @ matrix % 11, np.eye(d, dtype=np.int64))
    return inverse


def decode(apparatus_data, panel, prefix):
    """Only these four observers supply data. The three lanes are ordered by sender."""
    adj, base, links = apparatus_data
    assert prefix.shape == (3, 4, 3)
    frame = {panel[0]: 1}
    for _ in range(3):
        for p, i in enumerate(panel):
            if i in frame:
                for k, j in enumerate(adj[i]):
                    if j in panel:
                        sign = int(np.sign(prefix[0, p, k]))
                        value = frame[i] * sign * base[i, j]
                        assert frame.setdefault(j, value) == value
    assert len(frame) == 4
    aligned = prefix * np.array([frame[i] for i in panel])[None, :, None]
    matrix = response(adj, base, 3)[:, panel].reshape(-1, 20)
    inverse = inverse_mod_11(matrix)
    signed = (inverse @ aligned.ravel() + 5) % 11 - 5
    assert np.array_equal(matrix @ signed, aligned.ravel())
    q, g = abs(signed), np.sign(signed)
    assert np.all((3 <= q) & (q <= 5)) and g[panel[0]] == 1
    signs = base * g[None, :] * g[:, None]
    flips = reversed_links(q - 3, links)
    opening = signs.copy()
    for i, j in flips:
        opening[i, j] *= -1
        opening[j, i] *= -1
    return opening, signs, q


def correlations(adj, signs, links):
    """Compare every covariance with uniform enumeration at fixed settled signs."""
    incidence = np.zeros((20, len(links)), dtype=np.int64)
    for col, (i, j) in enumerate(links):
        incidence[[i, j], col] = 1
    bits = (np.arange(2**len(links))[:, None] >> np.arange(len(links))) & 1
    means = response(adj, signs, 8).sum(axis=2).reshape(160, 20)
    coefficient = means @ incidence
    raw = (3 + bits @ incidence.T) @ means.T
    centered = 2 * raw - 2 * (means @ np.full(20, 3)) - coefficient.sum(axis=1)
    assert abs(centered).max() < 1000000
    assert np.array_equal(centered.T @ centered, len(bits) * (coefficient @ coefficient.T))
    return coefficient @ coefficient.T


def check_release():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ref = json.loads((Path(__file__).parent / "records/reference_20.json").read_text())
    kit = apparatus(ref["home_of_screen"], ref["rings"])
    adj, base, links = kit
    assert sorted(i for p in PANELS for i in p) == list(range(20))
    for panel in PANELS:
        # Flipping the frame at a blind home changes a legal opening.
        early = response(adj, base, 2)[:, panel]
        blind = np.flatnonzero(~np.any(early, axis=(0, 1, 2)))
        assert len(blind) == 4
        g = np.ones(20, dtype=np.int64)
        g[blind[0]] = -1
        alternate = g[:, None] * base * g
        assert not np.array_equal(alternate, base)
        assert np.array_equal(response(adj, alternate, 2)[:, panel], early)
        assert np.any(response(adj, alternate, 3)[:, panel] @ np.full(20, 3) !=
                      response(adj, base, 3)[:, panel] @ np.full(20, 3))

    for run in ref["runs"].values():
        incoming = np.array([[run["sent"][f"{j},{i}"] for j in neighbors]
                             for i, neighbors in enumerate(adj)]).transpose(2, 0, 1)
        for panel in PANELS:
            opening, signs, q = decode(kit, panel, incoming[:3, panel].copy())
            forecast = response(adj, signs, 8) @ q
            assert np.array_equal(forecast, incoming)
            assert q.tolist() == run["deposits"]
            for key, matrix in [("opening", opening), ("settled", signs)]:
                assert all(matrix[j, i] == v for i, j, v in run[key])
        cov = correlations(adj, signs, links)
        assert np.any(cov[:20, -20:] != 0)
    return len(ref["runs"]), len(PANELS)


if __name__ == "__main__":
    print(check_release())
