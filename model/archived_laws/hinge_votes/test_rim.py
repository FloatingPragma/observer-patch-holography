"""Audit what an observer ring can read before it receives the central book."""

from collections import Counter
from fractions import Fraction
import json
from math import comb
from pathlib import Path

import pytest

from ..hinge.screen import Screen
from . import journal, rim, rim_trial, stock
from .anticipate import opposite


def test_local_columns():
    # Separate execution of the memory and outgoing lanes by the receiver.
    step = journal.UNIT >> 4
    for v in rim.LAUNCH:
        for b in rim.SIGNS:
            words = tuple(
                b[k] * (v[3 + k] if i == (k + 2) % 3 else v[i])
                for i in range(3)
                for k in range(3)
            )
            memory = tuple(
                (-v[(i + 1) % 3] * journal.UNIT, v[(i - 1) % 3] * journal.UNIT)
                for i in range(3)
            )
            sent, retained = journal.send(
                words, tuple(x * journal.UNIT for x in words), memory
            )
            out, kept = rim.first(v, b)
            assert out == sent[0] and kept == retained
            for x in out:
                assert abs(abs(x) % step - step // 2) * 400 > step
            assert rim.short_table()[rim.bins(out, 4)] == {v}
    assert len(rim.short_table()) == 419
    assert sum(len(v) > 1 for v in rim.short_table(3).values()) == 12
    # Without the gain the two uniform launches coincide up to scale.
    a = rim.first((2,) * 6, (1, 1, 1))[0]
    b = rim.first((3,) * 6, (1, 1, 1))[0]
    assert rim.bins(tuple(3 * x for x in a), 4) == rim.bins(tuple(2 * y for y in b), 4)


@pytest.mark.parametrize(
    "sparse,total,keys", [(True, 55808, 27786), (False, 2097152, 1623540)]
)
def test_extension_certificate(sparse, total, keys):
    samples = unique = 0
    ambiguous = set()
    for values in rim.LAUNCH:
        seen = {}
        for key, extra in rim.possibilities(values, sparse):
            samples += 1
            prev = seen.setdefault(key, extra)
            if extra != prev:
                ambiguous.add(
                    tuple(
                        j
                        for j, (x, y) in enumerate(zip(prev, extra, strict=True), 6)
                        if x != y
                    )
                )
        unique += len(seen)
    assert (samples, unique) == (total, keys)
    assert ambiguous == {(8, 11)}


def test_coverage():
    s = Screen(2)
    positions = {(h, k): rim.sites(s, h, k) for h in range(s.n_homes) for k in range(3)}
    repeats = Counter(
        tuple((v.index(x), i) for i, x in enumerate(v) if v.index(x) != i)
        for v in positions.values()
    )
    assert repeats == {(): 780, **{(p,): 60 for p in rim.REPEATS}}
    degree = stock.corners(s)
    for g in range(s.n_homes):
        assert rim.supports(s, g) == {v for k in range(3) for v in positions[g, k]}
    groups = Counter()
    for h, width, _, visible, readers in rim_trial.panels(s):
        for end in (6, 12):
            votes = Counter()
            for g in readers:
                sites = {
                    v
                    for k in range(3)
                    for i, v in enumerate(positions[g, k][:end])
                    if i not in (8, 11)
                }
                votes.update(sites)
            # Two interchangeable eligible corners beyond every reader's input.
            assert (
                sum(
                    d == 6 and v not in visible and not votes[v]
                    for v, d in enumerate(degree)
                )
                >= 2
            )
            if (width, end) == (5, 12):
                assert min(votes[v] for v in visible) >= 3
            missing = visible - votes.keys()
            minimum = min(votes[v] for v in visible if degree[v] == 6)
            groups[width, end, len(missing), minimum] += 1
            if (width, end) in [(5, 6), (6, 12)]:
                assert all(degree[v] == 5 for v in missing)
    assert groups == {
        (5, 12, 0, 3): 300,
        (6, 6, 3, 0): 260,
        (7, 12, 3, 0): 260,
        (7, 6, 7, 0): 180,
        (5, 6, 0, 2): 140,
        (6, 12, 0, 2): 140,
        (7, 6, 6, 0): 140,
        (5, 6, 0, 1): 120,
        (6, 12, 0, 1): 120,
        (5, 6, 1, 2): 60,
        (6, 12, 1, 2): 60,
        (6, 6, 4, 0): 60,
        (7, 12, 4, 0): 60,
        (5, 12, 0, 4): 20,
    }


def test_entropy_coefficients():
    for u in range(2, 151):
        for m in range(3):
            ratio = Fraction(comb(u, 2), comb(u, 2 - m))
            assert ratio == Fraction(u - 1, 2) ** m * (
                Fraction(2 * u, u - 1) if m == 2 else 1
            )


def test_one_false_report():
    s = Screen(2)
    signs = stock.signing(s, 14171102)
    _, _, _, visible, readers = rim_trial.panels(s)[0]
    support = {g: rim.supports(s, g) for g in readers}

    def capture(x):
        books = stock.pair(s, signs, x, 20)
        waves = [(b[1].wave, b[2].wave) for b in books]
        _, both = rim_trial.read(waves, True)
        reports = rim.ballots(s, both)
        true = {}
        for p in books[0][:6]:
            stock.extend(s, p, true)
        return true, reports, waves

    a, aa, x = capture(18)
    b, bb, y = capture(19)
    assert a != b
    assert [g for g in readers if x[g] != y[g]] == [22, 25, 31]
    assert [g for g in readers if aa[g] != bb[g]] == [22, 25, 31]
    for g in readers:
        wrong = {**aa, g: {v: 1 - b for v, b in a.items()}}
        assert rim.recover(readers + [g, g], support, wrong, visible) == a
        assert rim.recover(readers, support, {**aa, g: {}}, visible) == a
    # From a this costs two substitutions. From b it costs one.
    forged = {**aa, 22: bb[22], 25: bb[25]}
    assert rim.recover(readers, support, forged, visible) == b
    with pytest.raises(ValueError, match="quorum"):
        rim.recover(readers, support, {**aa, 22: {}, 25: {}}, visible)


def test_three_bit_tie():
    s = Screen(2)
    base = stock.signing(s, 14171102)
    answers = []
    for pair, b in [((103, 160), (-1, -1, 1)), ((42, 43), (1, -1, 1))]:
        signs = base.copy()
        for k, sign in enumerate(b):
            if -signs[1, k] != sign:
                signs = opposite(s, signs, s.across[1, k])
        books = stock.pair(s, signs, *pair)
        raw = books[12][1].wave
        assert rim.read(raw, 2, 3) == (10, 13, 10)
        assert rim.read(tuple(-x for x in raw), 2, 4) == rim.read(raw, 2, 4)
        answers.append(rim.read(raw, 2, 4))
    assert answers == [(20, 26, 20), (19, 26, 19)]


def test_different_signs_same_rim():
    s = Screen(2)
    signs = stock.signing(s, 14171102)
    a = stock.pair(s, signs, 14, 56)
    b = stock.pair(s, opposite(s, signs, 15), 14, 56)
    assert a[15][0] != b[15][0]
    for g, d in stock.distance(s, 15).items():
        if d >= 5:
            assert a[g][:3] == b[g][:3]


def test_releases():
    result = rim_trial.survey()
    if result != json.loads(Path(__file__).with_name("rim.json").read_text()):
        pytest.fail("Changed rim readings or comparison")
    for run in result["runs"]:
        complete = 320 if "pair" in run else 260
        assert run["one"]["complete_5"] == complete
        assert run["both"]["complete_6"] == complete
        assert run["both"]["complete_5"] == 320
    assert [r["first_change"] for r in result["matches"]] == [[1], [2], [3]]
    assert result["matches"][2]["choices"] == [87, 3741]
