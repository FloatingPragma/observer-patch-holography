"""Cross-check the damaged-book theorem and its limits independently."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np
import pytest
from .. import law
from ..reversal_readout import components, eligible_links
from ..screen import Screen
from . import syndrome


def test_replay():
    got = [syndrome.run(0, 0, 14130262), syndrome.run(1, 12, 14130263)]
    assert got == json.loads(Path(__file__).with_name("syndrome.json").read_text())
    for r in got:
        s = Screen(r["level"])
        assert r["single_erasures"] == s.n_homes * (
            1 + s.n_corners * (s.n_corners - 1) // 2
        )
        assert r["restored"] == s.n_corners - 1
        assert r["reconstructed"] == r["edges"] == s.n_homes * 3 // 2


def test_minimum_distance_with_other_trees():
    s = Screen(1)
    slots = syndrome.edges(s)
    for root in (0, 12, 27):
        rank = np.arange(s.n_corners)[::-1]
        parent, _ = law.tree(s, root=root, rank=rank)
        tree = {tuple(sorted((i, int(j)))) for i, j in enumerate(parent) if j >= 0}
        routes, code = syndrome.dictionary(s, slots, tree)
        assert any(
            closed and len(c) % 2 == 0
            for c, closed in components(s.n_homes, eligible_links(s, root, rank))
        ) == (root >= 12)
        # Reconstruct each incidence vector independently by adding root paths modulo two.
        base = np.zeros((s.n_corners, s.n_homes), dtype=int)
        for i in range(s.n_corners):
            u = i
            while u != root:
                h, k = s.slot(u, parent[u])
                base[i, [h, s.across[h, k]]] += 1
                u = parent[u]
        # Instead of subtracting a common path, compare parity for every pair.
        for a, b in combinations(range(s.n_corners), 2):
            v = np.frombuffer(code[a, b], dtype=np.uint8)
            assert np.array_equal(v % 2, (base[a] + base[b]) % 2)
        keys = np.array([list(w) for w in code.values()], dtype=np.uint8)
        # Check pairwise distance directly without the erasure reader.
        assert (
            min(
                np.count_nonzero(keys[:j] != keys[j], axis=1).min()
                for j in range(1, len(keys))
            )
            == 2
        )
        e = next(iter(tree))
        different = np.flatnonzero(np.frombuffer(code[e], dtype=np.uint8))
        assert len(different) == 2
        assert np.delete(np.frombuffer(code[e], dtype=np.uint8), different).sum() == 0
        assert routes[e] == (e,)


def binary_rank(rows):
    basis = {}
    for word in rows:
        while word:
            i = word.bit_length() - 1
            if i not in basis:
                basis[i] = word
                break
            word ^= basis[i]
    return len(basis)


@pytest.mark.parametrize("level", [0, 1, 2])
def test_closed_check_space(level):
    s = Screen(level)
    vertices = [0] * s.n_corners
    faces = [0] * s.n_homes
    for bit, ((u, v), (h, k)) in enumerate(syndrome.edges(s).items()):
        for c in (u, v):
            vertices[c] |= 1 << bit
        for f in (h, s.across[h, k]):
            faces[f] |= 1 << bit
    assert {w.bit_count() for w in faces} == {3}
    assert max(w.bit_count() for w in vertices) <= 6
    assert all(not ((f & v).bit_count() % 2) for f in faces for v in vertices)
    assert binary_rank(vertices) == s.n_corners - 1
    assert binary_rank(faces) == s.n_homes - 1
    assert binary_rank(vertices) + binary_rank(faces) == 3 * s.n_homes // 2


def test_late_reports():
    from . import late_votes

    expected = json.loads(Path(__file__).with_name("late_votes.json").read_text())
    for i, root in enumerate((0, 12)):
        value = late_votes.run(i, root, 14130264 + i)
        if value != expected[i]:
            pytest.fail(f"Exact receipt mismatch on Level {i}: {value!r}")
        assert value["minimum"] == 6
        s = Screen(i)
        u, v = value["side"]
        h, k = s.slot(u, v)
        pair = [h, s.across[h, k]]
        assert value["support"] == sorted({*pair, *s.across[pair].ravel()})


def test_late_signs_and_unknown_report():
    from itertools import product
    from .late_votes import reports

    for own, d, e, f in product(range(3), repeat=4):
        for signs in product((-1, 1), repeat=3):
            lanes = 3 * np.array(signs) * (np.array([d, e, f]) + 3)
            assert (
                reports(np.array([(own + 3) % 4]), lanes[None] % 16)[0]
                == own + 3 * d + 9 * e + 27 * f
            )
    with pytest.raises(ValueError, match="Invalid local residue"):
        reports(np.array([0]), np.array([[0, 1, 4]]))
