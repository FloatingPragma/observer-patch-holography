"""Audit ring discovery and complete all unmeasured transmissions in two orientations."""

from pathlib import Path
import json
import numpy as np
import pytest

from ..hinge.screen import Screen
from ..hinge import law
from . import rings_trial, surface_fit
from .byte_reader import P, inv


@pytest.mark.parametrize("control", [False, True])
def test_transfer(control):
    rows = rings_trial.survey(control)
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
    if rows != json.loads((root / "rings.json").read_text()):
        pytest.fail("Changed ring inference, repair or prediction")
    assert sum(r["corrected_pairs"] for r in rows) == 2550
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
    graph = surface_fit.surface(mate)
    opposite = [tuple(int(mate[i]) for i in reversed(r)) for r in graph]
    gain = 17
    scale = np.arange(1, s.n_homes + 1)
    truth = np.array(
        [
            int(y) * gain * int(scale[mate[d] // 3]) * inv(scale[d // 3]) % P
            for d, y in enumerate(signs.ravel())
        ]
    )
    if not surface_fit.closes(truth, graph, gain):
        gain = P - gain
    assert surface_fit.closes(truth, graph, gain)
    assert surface_fit.closes(truth, opposite, P - gain)
    tree, extra = surface_fit.choose(mate)
    seed = np.zeros_like(truth)
    seed[tree] = truth[tree]
    seed[mate[tree]] = truth[mate[tree]]
    assert np.array_equal(surface_fit.complete(mate, opposite, seed, P - gain), truth)
    other = surface_fit.complete(mate, graph, seed, P - gain)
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
        assert not surface_fit.closes(damaged, graph, gain)
    seed[[tree[-1], mate[tree[-1]]]] = 0
    with pytest.raises(ValueError, match="Insufficient"):
        surface_fit.complete(mate, graph, seed, gain)


def test_all_two_contact_erasures():
    from itertools import combinations
    from .contact_code import Checks

    s = Screen(0)
    signs, _, _ = law.settle_one_by_one(s, law.opening(s, 14130286))
    mate = (3 * s.across + s.back).ravel()
    graph = surface_fit.surface(mate)
    checks = Checks(mate, graph, 1)
    pairs = np.flatnonzero(np.arange(len(mate)) < mate)
    truth = signs.ravel().astype(np.int64) % P
    for d, b in combinations(pairs, 2):
        erased = truth.copy()
        erased[[d, b, mate[d], mate[b]]] = 0
        if not np.array_equal(checks.read(erased, (d, b)), truth):
            pytest.fail("Failed two-contact erasure")
    with pytest.raises(ValueError, match="guarantee"):
        checks.read(truth, (0, 1, 2))
    two = truth.copy()
    for d in (0, 1):
        two[[d, mate[d]]] = -two[[d, mate[d]]] % P
    # Two substitutions can be closer to a different valid report.
    other = checks.read(two)
    assert np.count_nonzero(other != truth) == 6 and np.count_nonzero(other != two) == 2
