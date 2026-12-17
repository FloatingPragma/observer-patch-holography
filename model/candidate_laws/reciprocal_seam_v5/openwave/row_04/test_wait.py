"""Replay the conditional path comparison without archive access."""

import itertools
import json

import numpy as np

from . import wait as w


def test_six_shared_origins_and_charge_at_the_same_contact():
    data = json.loads(w.RECEIPT.read_bytes())
    actual = w.report(data["input"])
    want = data["check"]
    assert actual["versions"] == want["versions"]
    assert actual["order"] == want["order"] == [6, 39, 40, 41, 46]
    rates = np.array(actual["strict_copy_plus"])
    np.testing.assert_allclose(rates, want["strict_copy_plus"], atol=2e-13, rtol=0)
    np.testing.assert_allclose(
        rates, [w.prediction(2), w.prediction(3)], atol=2e-13, rtol=0
    )
    gap = rates[1] - rates[0]
    # Two independently uncertain means for the short and long tree under each model.
    assert gap[0] - 4 * 0.0049 > abs(gap[1])
    assert gap[2] < -4 * 0.0049
    assert abs(gap[1]) < 1e-13


def test_same_initial_tape_and_common_field_convention():
    for path in (w.PATH, w.PATH[1:]):
        n = len(path)
        edges = list(itertools.pairwise(path))
        state = w.law.visit(
            w.law.launch([0] * (n - 1) + [6], [0] * (n - 1)), (n - 2, n - 1, n - 2)
        )
        assert len(state) == 4
        assert len({tape for _, _, tape in state}) == 2
        for (word, links, tape), amp in state.items():
            if word[-2:] != (4, 5):
                continue
            assert links == (0,) * (n - 1)
            strict = word[:-2] + (5, 4)
            other = links[:-1] + (-3,)
            assert state[strict, other, tape] == -amp
            sector = w.law.Sector(
                edges, dict(zip(sorted(path), word, strict=True)), links
            )
            assert sector.layers == tuple((i,) for i in range(n - 1))
            assert sector.fluxes[sector.words.index(strict)] == other
            assert sector.exterior == (0,) * (n - 1) + (-3,)
            # Drop only the empty release prefix, keeping both active visits.
            short = w.law.Sector(
                edges[-2:], dict(zip(path[-3:], word[-3:], strict=True)), links[-2:]
            )
            assert short.layers == ((0,), (1,))
    # Ignoring the phase on the idle birth link during every empty visit
    # would give this same two-active-visit answer on both trees.
    p = w.PATH[-3:]
    initial = w.law.visit(w.law.launch([0, 0, 6], [0, 0]), (1, 2, 1))
    final = w.law.distribution(w.law.release(initial, list(itertools.pairwise(p)), 2))
    assert (
        abs(sum(q for (v, _), q in final.items() if v[1] == 5) - w.prediction(0)[0])
        < 2e-13
    )
