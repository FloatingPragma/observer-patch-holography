"""Executable checks at the protocol, packet and inference boundaries."""

from fractions import Fraction as Q
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import pytest

from ..hinge import law
from ..hinge.screen import Screen
from . import align, forecast, replay, resolution, response, witness
from .kernel import reflect
from .read import audit, back, echoes, first


@pytest.mark.parametrize(
    "module, receipt",
    [
        (replay, "receipts.json"),
        (forecast, "forecast.json"),
        (response, "response.json"),
        (align, "align.json"),
        (witness, "witness.json"),
        (resolution, "resolution.json"),
    ],
)
def test_reproduction(module, receipt):
    expected = json.loads(Path(__file__).with_name(receipt).read_text(encoding="utf-8"))
    assert module.collect() == expected


@pytest.mark.parametrize("q", (3, 4, 5))
def test_local_reflection(q):
    x = [Q(i - 2, i + 1) for i in range(q)]
    y = reflect(x)
    assert reflect(y) == x
    assert sum(x) == sum(y)
    assert sum(v * v for v in x) == sum(v * v for v in y)
    for order in permutations(range(q)):
        assert reflect([x[i] for i in order]) == [y[i] for i in order]
    # The immediate coefficient on a difference of two incident lanes
    # cannot be changed by varying either of the storage words.
    assert y[0] - y[1] == x[1] - x[0]
    assert reflect([q] * 3 + [0] * (q - 3)) == [6 - q] * 3 + [6] * (q - 3)


def pair():
    s = Screen(0)
    setup = replay.execute(s, law.opening(s, replay.SEED))
    base = replay.toggle(s, -np.sign(setup[0]).astype(np.int8), 0, (0,))
    alt = replay.toggle(s, base, 5, range(3))
    return s, replay.execute(s, base), replay.execute(s, alt)


def test_wrong_lane_loss_and_wrong_order():
    s, base, alt = pair()
    with pytest.raises(ValueError, match="Missing signal"):
        echoes(s, base, alt, 0, 0)
    with pytest.raises(ValueError, match="appointments"):
        response.paired(s, 0, base, alt[:-1])
    wrong = alt.copy()
    wrong[[1, 2]] = wrong[[2, 1]]
    with pytest.raises(ValueError, match="Differential"):
        response.paired(s, 0, base, wrong)
    wrong = alt.copy()
    wrong[0, s.across[0, 0], s.back[0, 0]] *= -1
    with pytest.raises(ValueError, match="Differential"):
        response.paired(s, 0, base, wrong)
    with pytest.raises(ValueError, match="nonzero"):
        response.response(*response.paired(s, 0, base, base)[0])


def test_relay_local_calibration_and_conservation():
    s, book, _ = pair()
    assert first(s, book, 0)[0] == 4
    i, j = s.across[0, 0], s.back[0, 0]
    wrong = book.copy()
    wrong[0, i, j] *= 2
    with pytest.raises(ValueError, match="strengths"):
        first(s, wrong, 0)
    wrong = book.copy()
    wrong[-1, i, j] += 1
    with pytest.raises(ValueError, match="listeners"):
        audit(s, wrong, 0)
    # A common offset passes the differential check at the last send.
    # It still has to balance against the available squared norm.
    for k in range(3):
        i, j = s.across[0, k], s.back[0, k]
        book[-1, i, j] += 100 * book[0, i, j]
    with pytest.raises(ValueError, match="More power"):
        audit(s, book, 0)


def test_ambiguous_prefix_never_selects_a_coefficient():
    s = Screen(0)
    # Artificial reader control. Equal incident and outgoing words admit
    # every coefficient in the difference equation.
    prefix = np.full((4, s.n_homes, 3), Q(1), dtype=object)
    ties, unresolved, rates, predictions = forecast.forecast(s, prefix, 8)
    assert ties == unresolved == list(range(s.n_homes))
    assert rates == [None] * s.n_homes
    assert predictions is None


def test_identical_input_with_distinct_history():
    s = Screen(1)
    probe = replay.execute(s, law.opening(s, 14130150))
    setup = replay.toggle(s, -np.sign(probe[0]).astype(np.int8), 0, (0, 2))
    other = replay.toggle(s, setup, 1, range(3))
    assert np.array_equal(setup[0], other[0])
    x, y = [replay.execute(s, op) for op in (setup, other)]
    assert tuple(x[2, 0]) == tuple(y[2, 0]) == (Q(49, 12), Q(3), Q(7, 12))
    assert back(x[3], s, 0)[0] == Q(37, 100)
    assert back(y[3], s, 0)[0] == Q(-91, 100)


@pytest.mark.parametrize("r", (0, 1, 2))
def test_delay_by_stored_norm(r):
    # Independent calculation. For common input 1, memory b obeys
    # b' = (1+a) - a b. For alternating input use b' = -b.
    a = Q(3 - r, 3 + r)
    delays = response.delays(a)
    for i, phase in enumerate((1, -1)):
        if r == 0:
            assert delays[i] == 0
            continue
        b = (1 + a) / (phase + a)
        out = reflect([1] * 3 + [b] * r)
        assert out == [phase] * 3 + [phase * b] * r
        assert delays[i] == r * b * b / 3
    if r:
        # Even two quarter turns do not compose as a rigid delay.
        assert (a + 1j) ** 2 != -((1 + a * 1j) ** 2)


def test_consensus_keeps_alternatives_and_honest_disagreement():
    local = np.full((4, 3), Q(1), dtype=object)
    reports = [align.interpretations(local, i, [Q(1)] * 6) for i in range(3)]
    choices = align.consensus(reports)
    for q in (3, 4, 5):
        reading = (q, (Q(2),) * 4)
        assert reading in choices
        assert len(reports[0][reading]) == 15
    assert align.consensus([{}, reports[1], reports[2]]) == choices
    assert not align.consensus([{}, reports[1], {}])
    with pytest.raises(ValueError, match="other listeners"):
        witness.returns(local, 0, {0: [], 2: []}, set())


def test_independent_return_at_repeated_receipt():
    s = Screen(2)
    x = replay.execute(s, law.opening(s, 14130156))
    assert tuple(s.across[259, :1]) == (257,)
    k = s.back[259, 0]
    words = x[:6, 257, k]
    assert tuple(words[:3]) == (-2,) * 3
    alternatives = align.interpretations(x[1:5, 259], 0, words)
    (reading,) = alternatives
    matches = alternatives[reading]
    assert len(matches) == 3
    earlier = align.extend(reading, x[0, 259], x[1, 259], 0, words, matches)
    assert len(earlier) == 2
    books = {v: witness.series(s, x, 257, v, 0) for v in range(3) if v != k}
    replies = witness.returns(x[:6, 257], k, books, matches)
    assert {pos[0]: {v[0] for v in vs} for (pos, _), vs in replies.items()} == {
        0: {Q(-10, 3)},
        1: {Q(-2, 3)},
        2: {Q(-58, 27)},
    }
    assert x[3, 259, 0] == Q(-58, 27)


@pytest.mark.parametrize("q", (3, 4, 5))
def test_residual_sensitivity(q):
    for lane in range(3):
        coefficients = []
        for i in range(8):
            v = [0] * 8
            v[i] = 1
            coefficients.append(resolution.residual(q, v[:3], v[3], v[4:7], v[7], lane))
        assert sum(map(abs, coefficients)) == resolution.weight(q)


def test_precision_receipts_use_the_same_deliveries():
    def saved(name):
        return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))

    limits = saved("resolution.json")
    windows = saved("align.json")
    assert set(limits) == set(windows)
    assert min(Q(v["strict_error_limit"]) for v in limits.values()) == Q(1, 675)
    assert sum(v["rounded_books"] for v in limits.values()) == 2520
    for run, v in limits.items():
        assert v["sha256"] == windows[run]["sha256"]
