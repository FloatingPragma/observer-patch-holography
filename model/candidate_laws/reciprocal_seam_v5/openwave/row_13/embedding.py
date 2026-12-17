"""Identify the tape, field and swap of the law on the whole signed sector."""

import json
from itertools import combinations, pairwise, permutations, product
from pathlib import Path

import numpy as np
from sympy import Matrix

from ... import dynamics as v
from ...base import release
from ...base.electric import swap_term
from ...research.holography.receivers import stream
from ..row_04.panel import ranks
from ..world.frames import admit


def chart():
    records = json.loads(
        (Path(__file__).parent.parent / "baryons/guide.json").read_text()
    )
    assert records["manifest"] == stream.PIN
    table = records["records"]
    homes = [r["key"] for r in table]
    admit(homes)

    def priority(u, v):
        return ranks(bytes.fromhex(u["row24"]))[u["neighbors"].index(v["key"])]

    depths = [priority(a, b) for a, b in pairwise(table)]
    assert depths == [priority(b, a) for a, b in pairwise(table)]
    assert min(depths) > 0 and len(set(depths)) == 9
    order = sorted(range(9), key=depths.__getitem__)
    edges = [(homes[k], homes[k + 1]) for k in order]
    layers = [[order[t] for t in layer] for layer in release.layers(edges)]
    return {
        "manifest": stream.PIN,
        "holders": homes,
        "priorities": depths,
        "layers": layers,
    }


def colour_frame(guide):
    """Intertwine adjacent transpositions starting with two independent determinants."""
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    moves = [
        [words.index(t[:k] + t[k : k + 2][::-1] + t[k + 2 :]) for t in words]
        for k in range(5)
    ]

    def sign(t):
        if len(set(t)) < 3:
            return 0
        return (-1) ** sum(a > b for a, b in combinations(t, 2))

    def det(word):
        return sign(word[:3]) * sign(word[3:])

    # All descendants of the first column are signed partitions into two triples.
    columns = [[det(t) for t in words]]
    turns = [guide.det]
    for i, col in enumerate(columns):
        for move, swap in zip(moves, guide.signs, strict=True):
            y = [col[j] for j in move]
            if Matrix(columns + [y]).rank() > len(columns):
                columns.append(y)
                turns.append(swap @ turns[i])
    assert len(columns) == 5
    frame = np.array(columns).T @ np.linalg.inv(np.array(turns).T) / 6
    np.testing.assert_allclose(frame.T @ frame, np.eye(5), rtol=0, atol=1e-13)
    for move, swap in zip(moves, guide.signs, strict=True):
        np.testing.assert_allclose(frame[move], frame @ swap, rtol=0, atol=1e-13)
    # Equality of the rightmost colours is one half of their even projection.
    c = np.array(columns).T
    equal = c[[t[4] == t[5] for t in words]]
    assert np.array_equal(4 * equal.T @ equal, c.T @ (c + c[moves[4]]))
    return frame


def embedding(guide):
    assert v.Sector is release.Sector
    assert v.Q[1:6] == (1, 1, 1, 0, -3)
    for a, b, e in product(range(1, 6), range(1, 6), range(-6, 7)):
        (term,) = v.write(a, b, e)
        assert (term.left, term.right, term.flux, term.collar, term.amplitude) == (
            a,
            b,
            e,
            None,
            1,
        )
        flip = swap_term(a, b, e)
        assert (flip.left, flip.right, flip.flux) == (b, a, e + v.Q[b] - v.Q[a])
    words, _, _, cuts = guide.data
    assert len(set(map(tuple, words))) == 1260
    assert np.all(np.sort(words, axis=1) == [1] * 6 + [4, 4, 5, 5])
    assert np.array_equal(cuts, np.cumsum(np.asarray(v.Q)[words], axis=1))
    assert np.max(abs(cuts)) == 6
    assert np.array_equal(guide.d, cuts[:, :-1] ** 2 / release.PHASE_DENOMINATOR)
    np.testing.assert_allclose(
        guide.y, np.repeat(guide.d.sum(1), 5), rtol=0, atol=1e-14
    )
    frame = colour_frame(guide)
    for k, (gate, ix) in enumerate(guide.gates):
        swapped = words.copy()
        swapped[:, [k, k + 1]] = words[:, [k + 1, k]]
        assert np.array_equal(swapped, words[ix])
        # Check the only nonzero block in every row against the physical colour swap.
        cols = gate.tocoo()
        assert np.array_equal(ix[cols.row // 5], cols.col // 5)
        blocks = np.zeros((1260, 5, 5))
        blocks[cols.row // 5, cols.row % 5, cols.col % 5] = cols.data
        both = (words[:, k : k + 2] == 1).all(1)
        target = np.repeat(np.eye(5)[None], 1260, axis=0)
        target[both] = np.asarray(guide.signs)[(words[both, :k] == 1).sum(1)]
        np.testing.assert_allclose(blocks, target, rtol=0, atol=1e-13)
    return frame
