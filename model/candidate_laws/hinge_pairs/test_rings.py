"""Audit ring discovery and complete all unmeasured transmissions in two orientations."""

from pathlib import Path
import json
import numpy as np
import pytest

from ..hinge.screen import Screen
from ..hinge import law
from . import rings_trial, surface_fit as rings
from .byte_reader import P, inv


@pytest.mark.parametrize("control", [False, True])
def test_transfer(control):
    rows = rings_trial.survey(control)
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
    if rows != json.loads((root / "rings.json").read_text()):
        pytest.fail("Changed ring inference, repair or prediction")
    assert sum(r["inferred_lanes"] for r in rows) == 1700
    assert sum(r["changed_responses"] for r in rows) == (0 if control else 820)
    for r in rows:
        assert r["pentagons"] == 12
        assert r["hexagons"] == 10 * (4 ** r["level"] - 1)
        assert r["wrong_root_misses"] and r["changed_side_misses"]


def test_both_roots_and_every_omitted_edge():
    s = Screen(1)
    # Independent geometric check of the proof on settled signs, outside the reader.
    signs, _, _ = law.settle_one_by_one(s, law.opening(s, 14130287), root=12)
    mate = (3 * s.across + s.back).ravel()
    graph = rings.surface(mate)
    opposite = [tuple(int(mate[i]) for i in reversed(r)) for r in graph]
    gain = 17
    scale = np.arange(1, s.n_homes + 1)
    truth = np.array(
        [
            int(y) * gain * int(scale[mate[d] // 3]) * inv(scale[d // 3]) % P
            for d, y in enumerate(signs.ravel())
        ]
    )
    if not rings.closes(truth, graph, gain):
        gain = P - gain
    assert rings.closes(truth, graph, gain)
    assert rings.closes(truth, opposite, P - gain)
    tree, extra = rings.choose(mate)
    seed = np.zeros_like(truth)
    seed[tree] = truth[tree]
    seed[mate[tree]] = truth[mate[tree]]
    assert np.array_equal(rings.complete(mate, opposite, seed, P - gain), truth)
    other = rings.complete(mate, graph, seed, P - gain)
    assert other[extra] != truth[extra]
    colour = np.zeros(s.n_homes, dtype=int)
    colour[0] = 1
    for d in tree:
        colour[mate[d] // 3] = -colour[d // 3]
    assert np.all(colour != 0)
    factors = colour.repeat(3)
    assert np.array_equal(other, (-factors * factors[mate] * truth) % P)
    for d in np.flatnonzero(seed == 0):
        damaged = truth.copy()
        damaged[[d, mate[d]]] = -damaged[[d, mate[d]]] % P
        assert not rings.closes(damaged, graph, gain)
    seed[[tree[-1], mate[tree[-1]]]] = 0
    with pytest.raises(ValueError, match="Insufficient"):
        rings.complete(mate, graph, seed, gain)
