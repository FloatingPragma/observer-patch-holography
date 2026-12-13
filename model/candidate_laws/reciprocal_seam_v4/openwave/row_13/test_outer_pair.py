"""Replay the separated comparisons using the full signed-sector visits."""

import json
from pathlib import Path

import numpy as np

from . import outer_pair as t
from ...runner import check

f = t.f
DATA = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_bound_and_control():
    check(t.read(), DATA)
    for name, lower in (
        ("right", 0.00173),
        ("left", 0.00147),
        ("right_second", 0.00046),
    ):
        row = DATA["comparisons"][name]
        assert min(row["fraction_per_uniform_launch"]) > 8.68e-6
        assert abs(row["withheld"]["imaginary"] - row["before"]["imaginary"]) < 1e-12
        # Include errors in four F means and in both measured success norms.
        den = row["after"]["weight"] + row["before"]["weight"]
        gap = row["difference"] - 2 * (1 + 10) * 1e-6
        assert gap / (den + 2e-6) > lower
        assert all(
            not (a <= 5 < b and (a <= 1 or b >= 10))
            for a in range(12)
            for b in range(a, min(a + 5, 12))
        )


def test_signed_visits():
    data, _, _ = f.e.m.sector(12)
    words, stride, codes, cuts = data
    swaps, determinant = f.e.projection()
    ops = [(np.eye(5) + 1j * s) / (1 + 1j) for s in swaps]
    gates = [f.e.m.gate(k, data, ops) for k in range(11)]
    phase = np.exp(-1j * np.sum(cuts.astype(float) ** 2, axis=1) / 108)
    full = np.column_stack([np.repeat(f.WORDS, 120, 0), np.tile(f.WORDS, (120, 1))])
    indices = np.searchsorted(codes, full @ stride)
    np.testing.assert_array_equal(words[indices], full)
    keep = (full[:, 5] == 0) | (full[:, 6] == 0)
    _, a, _, _ = f.half(True)
    _, b, _, _ = f.half(False)
    for name, row in DATA["comparisons"].items():
        start = np.array(row["starts"])
        pos = np.searchsorted(codes, start @ stride)
        np.testing.assert_array_equal(words[pos], start)
        loc = slice(10, 12) if name.startswith("right") else slice(0, 2)
        outer = (words[:, loc] == 4).sum(axis=1)
        assert sorted(outer[pos].tolist()) == [0, 1]
        v = np.zeros((len(words), 5, 2), complex)
        v[pos, :, np.arange(2)] = determinant
        # Forward z. For U†y reverse the layers, using conjugation
        # around each symmetric total layer (the input is real).
        for col, layers in ((1, f.LAYERS), (0, f.LAYERS[::-1])):
            q = v[:, :, col : col + 1]
            for layer in layers:
                q *= phase[:, None, None]
                for link in layer:
                    gates[link](q)
            if col == 0:
                q[:] = q.conj()
            if name != "right_second":
                assert not np.any(q[outer != outer[pos[col]]])
            assert abs(np.linalg.norm(q) - 1) < 1e-12
        out = v[indices[keep]]
        w = np.einsum("nki,k->ni", out, determinant)
        np.testing.assert_allclose(
            out, w[:, None, :] * determinant[None, :, None], atol=1e-13
        )
        for col, key in ((0, "before"), (1, "after")):
            vkeep = np.zeros(len(full), complex)
            vkeep[keep] = w[:, col]
            norm = np.linalg.norm(vkeep)
            assert abs(norm - row[key]["weight"]) < 1e-12
            base = (full == start[1 - col]).all(axis=1)
            assert not np.any(vkeep[base])
            left, right = (vkeep / norm, base) if col == 0 else (base, vkeep / norm)
            for s, pred in zip((1j, -1j), row[key]["means"], strict=True):
                h = (left + s * right).reshape(120, 120) / np.sqrt(2)
                assert abs(np.vdot(h, a @ h + h @ b.T) - pred) < 1e-11


def test_minimum_span_of_changed_labels():
    """Overcount paths by allowing a stay or an exchange at every contact."""
    for name, row in DATA["comparisons"].items():
        y, z = np.array(row["starts"])
        for start, target, layers in ((z, y, f.LAYERS), (y, z, f.LAYERS[::-1])):
            words = start[None, :]
            for layer in layers:
                for j in layer:
                    moved = words.copy()
                    moved[:, [j, j + 1]] = words[:, [j + 1, j]]
                    words = np.vstack([words, moved])
            half = np.sort(words[:, :6], axis=1)
            same = (half == [0, 1, 1, 1, 4, 5]).all(axis=1)
            keep = same & ((words[:, 5] == 0) | (words[:, 6] == 0))
            changed = words[~keep] != target
            assert changed.any(axis=1).all()
            spans = 12 - changed.argmax(axis=1) - changed[:, ::-1].argmax(axis=1)
            assert spans.min() >= (6 if name == "right" else 7)
            if name != "right":
                first = set(changed[spans == 7].argmax(axis=1))
                assert first <= ({0, 1} if name == "left" else {4, 5})
