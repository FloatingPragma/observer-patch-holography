"""Cross-check the executable packet against the actual Lean definitions."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import re

import numpy as np
import pytest
from flint import ctx

from . import frames, instrument, law
from ...executable_model import carrier

ROOT = Path(__file__).resolve().parents[3] / "Lean"


def packet(faces, relabel):
    text = (ROOT / "ObserverPatchHolography/CoreAxioms.lean").read_text()
    body = text.split("def orientedFaces :", 1)[1].split("/--", 1)[0]
    expected = re.findall(r"\((\d+),\s*(\d+),\s*(\d+)\)", body)
    assert len(expected) == 20
    assert Counter(tuple(map(int, row)) for row in expected) == Counter(faces)
    graph = (ROOT / "Screen/PortFrameGram.lean").read_text()
    cases = graph.split("def neighbors :", 1)[1].split("/--", 1)[0]
    edges = Counter()
    for i, near in re.findall(r"\|\s*(\d+)\s*=>\s*\[([\d, ]+)\]", cases):
        edges.update((int(i), int(j)) for j in near.split(","))
    assert len(edges) == 60 == sum(edges.values())
    assert edges == Counter((a, b) for f in faces for a, b in zip(f, f[1:] + f[:1]))
    assert sorted(relabel) == list(range(12))
    assert all(relabel[frames.opposite[i]] == 11 - relabel[i] for i in range(12))
    assert {tuple(sorted((relabel[a], relabel[b]))) for a, b in carrier.CELL_SEAMS} == {
        (i, j) for i, j in edges if i < j
    }
    for i in range(12):
        ring = frames.R[i]
        assert len(set(ring)) == len(ring) == 5
        assert all((relabel[i], relabel[j]) in edges for j in ring)
        for j, k in zip(ring, ring[1:] + ring[:1]):
            assert (relabel[j], relabel[k]) in edges


def test_boundary_and_wrong_order_controls():
    packet(frames.faces, frames.lean)
    a, b, c = frames.faces[0]
    with pytest.raises(AssertionError):
        packet(((a, c, b), *frames.faces[1:]), frames.lean)
    with pytest.raises(AssertionError):
        packet(frames.faces, (frames.lean[1], frames.lean[0], *frames.lean[2:]))


def test_proposal_axes_and_turns_have_the_basis_orientation():
    # The ballot and the Lean basis use different port numbers. A mirror keeps
    # every scalar product, including the probabilities in projection.py.
    faces = {tuple(frames.lean.index(i) for i in face) for face in frames.faces}
    cycles = {t[j:] + t[:j] for t in faces for j in range(3)}
    assert len(set(frames.turns)) == 60
    for g in frames.turns:
        assert {tuple(g[i] for i in t) for t in cycles} == cycles

    def check_handedness(axes):
        for a, b, c in faces:
            x, y, z = axes[a], axes[b], axes[c]
            det = sum(
                x[i] * (y[(i + 1) % 3] * z[i - 1] - y[i - 1] * z[(i + 1) % 3])
                for i in range(3)
            )
            assert det > 0, "Reversed proposal frame"

    with ctx.workprec(160):
        axes = law.unit_axes()
        check_handedness(axes)
        with pytest.raises(AssertionError, match="Reversed proposal frame"):
            check_handedness([(-x, y, z) for x, y, z in axes])


def test_all_commands_all_charts():
    # Every signed single-port hold used by the service, before rounding.
    for frame, i, sign in product(frames.turns, range(12), (-1, 1)):
        strengths = np.eye(12)[i] * sign
        local = strengths[list(frame)]
        probes = np.eye(13)[:, [frame.index(0), frame.index(1)]]
        matrix = instrument.act(local, probes, instrument.P - instrument.phi)
        expected = instrument.act(
            strengths, np.eye(13)[:, :2], instrument.P - instrument.phi
        )
        assert np.max(abs(matrix - expected[[*frame, 12], :])) < 1e-12


def test_bracket_corruption(monkeypatch):
    # Keep skew symmetry and all matrix sizes but change one answer.
    changed = instrument.A0.copy()
    changed[0, 1, 2] += 1
    changed[0, 2, 1] -= 1
    monkeypatch.setattr(instrument, "A0", changed)
    monkeypatch.setattr(instrument, "D", changed + instrument.phi * instrument.A1)
    with pytest.raises(AssertionError):
        instrument._brackets()


def test_binary64_is_only_a_pulse_approximation():
    # This functional kills the span for every far-ring coefficient t.
    def witness(m):
        return m[..., 11, 4] + m[..., 0, 1] + m[..., 10, 6]

    a, b = instrument.A0, instrument.A1
    assert not witness(a).any() and not witness(b).any()
    # L([D_0,D_1]) has coefficients -2, -2, 2 in 1, t, t².
    def bracket(x, y):
        return x[0] @ y[1] - y[1] @ x[0]

    assert witness(bracket(a, a)) == -2
    assert witness(bracket(a, b) + bracket(b, a)) == -2
    assert witness(bracket(b, b)) == 2
    # With the exact golden ratio this vanishes. Interpret every stored
    # float as its exact dyadic rational and the same bracket escapes.
    t = Fraction(instrument.phi)
    d = np.vectorize(Fraction, otypes=[object])(instrument.D[:2])
    assert witness(bracket(d, d)) == 2 * (t * t - t - 1) != 0


def test_numerical_generator_is_bound_to_the_exact_pair(monkeypatch):
    changed = instrument.D.copy()
    changed[0, 1, 2] = np.nextafter(changed[0, 1, 2], np.inf)
    changed[0, 2, 1] = -changed[0, 1, 2]
    monkeypatch.setattr(instrument, "D", changed)
    with pytest.raises(AssertionError, match="Pulse generator"):
        instrument._brackets()


def test_command_domain():
    # NumPy can broadcast a singleton over every port. A complex strength
    # can give a nonunitary pulse even when all the generators are skew.
    v = tuple(Fraction(i - 5, 7) for i in range(12))
    probe = np.eye(13, dtype=complex) * (1 + 1j)
    result = instrument.act(v, probe, Fraction(1, 8))
    assert np.allclose(result.conj().T @ result, 2 * np.eye(13), atol=1e-12, rtol=0)
    for bad in ((1,), v[:-1], v + (0,), (1j,) * 12, (np.nan,) * 12):
        with pytest.raises(ValueError):
            instrument.act(bad, probe, 1)
        with pytest.raises(ValueError):
            instrument.expose(frames.ports, bad, instrument.P)
    for bad in (np.inf, 1j, np.nan):
        with pytest.raises(ValueError):
            instrument.act(v, probe, bad)
        with pytest.raises(ValueError):
            instrument.expose(frames.ports, v, bad)
    with pytest.raises(ValueError, match="proper cell turn"):
        instrument.expose(frames.opposite, v, instrument.P)
