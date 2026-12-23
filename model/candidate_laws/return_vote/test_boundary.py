"""Cross-check the executable packet against the actual Lean definitions."""

from collections import Counter
from itertools import product
from pathlib import Path
import re

import numpy as np
import pytest

from . import frames, instrument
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
    with pytest.raises(AssertionError):
        instrument._brackets()
