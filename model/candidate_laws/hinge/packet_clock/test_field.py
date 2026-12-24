"""An independent five-sector calculation for the uniform gap certificate."""

from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from ..screen import Screen
from . import field_modes, field_panel, field_replay
from .field import Patch, elapsed, unfold
from ..three_regions import rotation


def cone(radius):
    # Glue y-axis of each sector to the next sector's x-axis.
    def vertex(k, i, j):
        if i:
            return (k, i, j)
        return ((k + 1) % 5, j, 0) if j else (0, 0, 0)

    triangles = []
    for k in range(5):
        for i in range(radius):
            for j in range(radius - i):
                a = vertex(k, i, j)
                b = vertex(k, i + 1, j)
                c = vertex(k, i, j + 1)
                triangles.append((a, b, c))
                if i + j + 2 <= radius:
                    triangles.append((vertex(k, i + 1, j + 1), c, b))
    owner = {}
    for h, tri in enumerate(triangles):
        for i, u in enumerate(tri):
            assert (u, tri[i - 1]) not in owner
            owner[u, tri[i - 1]] = h
    signs = {(u, v): 1 if u < v else -1 for u, v in owner if (v, u) in owner}
    vertices = {u for u, v in signs}
    for u in sorted(vertices, key=lambda p: sum(p[1:])):
        k, i, j = u
        if i + j == radius:
            continue
        row = [s for (a, b), s in signs.items() if a == u]
        assert len(row) == (5 if i + j == 0 else 6)
        if np.prod(row) < 0:
            v = (k, i + 1, j)
            signs[u, v] *= -1
            signs[v, u] *= -1
    a = np.zeros((len(triangles), len(triangles)), dtype=np.int64)
    for (u, v), sgn in signs.items():
        a[owner[v, u], owner[u, v]] = sgn
    assert np.array_equal(a, -a.T)
    return a, np.array([i for i, t in enumerate(triangles) if (0, 0, 0) in t])


def table(radius):
    a, ring = cone(radius)
    b = a @ a + 3 * np.eye(len(a), dtype=int)
    star = ring[[0, 2, 4, 1, 3]]
    signs = [1]
    for i, j in zip(star[:-1], star[1:], strict=True):
        signs.append(signs[-1] * b[i, j])
    assert abs(signs[-1]) == 1 and signs[-1] * b[star[-1], star[0]] == 1
    x = np.eye(len(a), dtype=int)[:, star] * signs
    powers = []
    for _ in range(6):
        block = x[star] * np.array(signs)[:, None]
        assert np.array_equal(block, block.T)
        assert all(
            np.array_equal(row, np.roll(block[0], i)) for i, row in enumerate(block)
        )
        powers.append(block[0, :3].tolist())
        x = b @ x
    return powers


@pytest.mark.parametrize(
    "module,filename",
    [
        (field_replay, "field.json"),
        (field_panel, "field_panel.json"),
        (field_modes, "field_modes.json"),
    ],
)
def test_literal_releases(module, filename):
    saved = json.loads(Path(__file__).with_name(filename).read_text(encoding="utf-8"))
    assert module.collect() == saved


def test_independent_cone():
    expected = [
        [1, 0, 0],
        [0, 1, 0],
        [6, -1, 1],
        [-2, 9, -1],
        [48, -13, 10],
        [-34, 84, -15],
    ]
    for size in (6, 7, 8):
        assert table(size) == expected
    powers = []
    for a, b, c in expected:
        powers.append(np.array([np.roll([a, b, c, c, b], i) for i in range(5)]))
    v = np.array([[1, -1, 1, -1, 0], [0, 1, -1, 1, -1]]).T
    # (4B^2 - 6B - 9)^2
    coeffs = np.convolve([-9, -6, 4], [-9, -6, 4])
    g, d = [
        v.T @ sum(c * powers[i + j] for i, c in enumerate(coeffs)) @ v for j in (0, 1)
    ]
    assert g.tolist() == [[6236, -5011], [-5011, 6236]]
    q = 3 * g + d
    assert q.tolist() == [[-658, 588], [588, -658]]
    for sign in (-1, 1):
        a, b = np.array([1, sign]), Q(2, 35)
        assert Q(int(-a @ q @ a), int(a @ g @ a)) >= b


def test_corner_blocks():
    for length in (5, 6):
        # Direct the sides of a ring. The product constraint chooses the last.
        for mask in range(1 << (length - 1)):
            values = [(-1) ** (mask >> j & 1) for j in range(length - 1)]
            values.append(int(np.prod(values)))
            u = np.roll(np.diag(values), 1, axis=1)
            block = np.eye(length, dtype=int) + u @ u + u.T @ u.T
            if length == 6:
                assert np.array_equal(block @ block, 3 * block) and np.trace(block) == 6
            else:
                # The star has one more step per vertex, with trivial total sign.
                assert np.array_equal(np.linalg.matrix_power(u, 5), np.eye(5))
                assert np.array_equal(
                    block @ block @ block
                    - 4 * block @ block
                    + 2 * block
                    + 3 * np.eye(5, dtype=int),
                    np.zeros((5, 5)),
                )


def test_damaged_return_and_wrong_preparation():
    x = np.array([[3, 4], [12, 7]], dtype=object)
    with pytest.raises(ValueError, match="calibration"):
        field_modes.read_column(x, -x, 0)
    with pytest.raises(ValueError, match="Inconsistent two-"):
        field_modes.recover(
            np.array([3 * np.eye(2, dtype=int), -55 * np.eye(2, dtype=int)])
        )
    with pytest.raises(ValueError, match="Inconsistent colour"):
        unfold(Screen(4), 0, 6)
    with pytest.raises(ValueError, match="square"):
        elapsed(Q(4, 27))


def test_forced_columns_and_tie():
    fits = field_panel.Fits([[1, 1, 0, 2], [0, 0, 1, 3]])
    assert fits.fixed == {2: 3}
    assert fits.accepts([2, 2, 3, 13])
    assert not fits.accepts([2, 1, 3, 13])
    with pytest.raises(ValueError, match="inconsistent"):
        field_panel.Fits([[1, 2], [1, 3]])


def test_phase_separation_and_moment_noise():
    pairs = [field_replay.phase(Q(-1, 3), n) for n in range(1, 9)]
    assert min(
        max(abs(x - y) for x, y in zip(a, b, strict=True))
        for a, b in combinations(pairs, 2)
    ) > Q(2, 5)
    assert Q(50 + 18, 20000 - 18) < Q(1, 5)
    assert 864 * (25 + Q(128, 27)) / (18 * 20000 - 864) < Q(1, 9)
    with pytest.raises(ValueError, match="Unresolved"):
        field_replay.infer(pairs[4], 4)


def test_actual_clocks_keep_only_their_own_class():
    s = Screen(4)
    _, perm = rotation(s)
    book, _ = field_replay.run(s, 14130160, "hinge", 8, perm)
    p = Patch(s, 1022, 8, book[0])
    here = 3 * p.ids[:, None] + np.arange(3)
    for n, row in enumerate(book[1::2], 1):
        full = row.ravel()[here] - row.ravel()[perm.ravel()[here]]
        active = full.copy()
        active[~p.active] = 0
        assert p.read(full) == p.read(active) == field_replay.prediction(n)
        assert p.moments(full) == p.moments(active) == field_replay.spatial(n)
        # Replacing every unobserved lane by a false value must have no effect.
        full[~p.active] = 10**18
        assert p.read(full) == p.read(active)
        assert p.moments(full) == p.moments(active)
        assert p.spectrum(active)[0] == 18 * 9**n
        assert p.moments(active, False) != p.moments(active)
        if n > 1:
            previous = book[2 * n - 3].ravel()
            prev = previous[here] - previous[perm.ravel()[here]]
            undone = p.previous(p.previous(active))
            assert np.array_equal(undone[p.pick], 81 * prev[p.pick])
