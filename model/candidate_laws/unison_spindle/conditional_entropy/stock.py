"""Find native four- and eight-word stocks in the two receivers' transactions."""

from itertools import product

import numpy as np

from ...unison_loom import reader
from ..causal_clock.records import words


def motifs(mesh):
    """Choose vertex-disjoint groups before inspecting any loads or settings."""
    terminal = {}
    for e in np.flatnonzero((mesh.slot == 2).all(axis=1)):
        for j, home in enumerate(mesh.pair[e]):
            terminal[home] = (e, j)
    used = set()
    for k in (2, 1):
        for parent in np.flatnonzero((mesh.slot == 1).sum(axis=1) == k):
            ends = mesh.pair[parent]
            if min(mesh.slot[parent]) < 1:
                continue
            follow = np.flatnonzero(mesh.slot[parent] == 1)
            if not all(ends[i] in terminal for i in follow):
                continue
            children = [(i, *terminal[ends[i]]) for i in follow]
            homes = set(ends) | {mesh.pair[e, 1 - j] for _, e, j in children}
            if len(homes) != 2 + k or used & homes:
                continue
            used.update(homes)
            yield parent, children


def choices(k):
    return np.asarray(list(product([0, 1], repeat=k)), int)


def groups(info, tape, *, final_only=False):
    """Branch 0 leaves all children unchanged. Remaining rows expose all winners."""
    mesh = reader.layout(info)
    table = words(info, mesh)
    bit = (tape["lo"] > tape["hi"]).astype(int)
    a, b, x, y = table.transpose(2, 0, 1)
    np.testing.assert_array_equal(x, (a + b) // 2 + (a + b) % 2 * bit)
    np.testing.assert_array_equal(x + y, a + b)
    seen = np.ones(len(a), bool)
    if final_only:
        if len(a) >= 2:
            seen[-1] = False
    else:
        seen[1:-1] = False
    rows = {1: [], 2: []}
    for e, children in motifs(mesh):
        k = len(children)
        possible = ~seen & ((a[:, e] + b[:, e]) % 2 == 1)
        small = (a[:, e] + b[:, e]) // 2
        i0, f0, j0 = children[0]
        first = table[:, f0, 1 - j0] - small
        blocked = first if i0 == 0 else 1 - first
        for i, f, j in children:
            # The tip's entering load has no dependence on this central winner.
            tip = table[:, f, 1 - j]
            possible &= tip == small + (blocked if i == 0 else 1 - blocked)
            np.testing.assert_array_equal(table[:, f, j], table[:, e, 2 + i])
        possible &= (blocked == 0) | (blocked == 1)
        edges = np.array([e] + [f for _, f, _ in children], int)
        for t in np.flatnonzero(possible):
            seen[t] = True
            hi = int(blocked[t])
            # At an exposed child the lower address receives small + its sign bit.
            gains = np.zeros((1 + 2**k, k + 1), int)
            gains[0, 0] = small[t] + hi - a[t, e]
            gains[1:, 0] = small[t] + 1 - hi - a[t, e]
            for col, (i, f, j) in enumerate(children):
                low_input = (hi ^ i) if j else (1 ^ hi ^ i)
                gains[1:, col + 1] = choices(k)[:, col] - low_input
            hidden = bit[t, e] == hi
            child_word = int(bit[t, edges[1:]] @ (2 ** np.arange(k)[::-1]))
            case = 0 if hidden else 1 + child_word
            observed = x[t, edges] - a[t, edges]
            np.testing.assert_array_equal(gains[case], observed)
            if hidden:
                np.testing.assert_array_equal(a[t, edges[1:]], b[t, edges[1:]])
            else:
                np.testing.assert_array_equal(abs(a[t, edges[1:]] - b[t, edges[1:]]), 1)
            rows[k].append(
                (t, edges, hi, int(not hidden) * 2**k + child_word, case, gains)
            )
    return (
        mesh,
        x - a,
        {
            k: tuple(map(np.asarray, zip(*sorted(g), strict=True)))
            for k, g in rows.items()
            if g
        },
    )
