"""Audit first-wave discrimination, clock agreement and conservation on Hinge Votes."""

from itertools import product
import json
from pathlib import Path
import numpy as np
from flint import arb, ctx, fmpq as Q
import pytest
from ..hinge_ratio.kernel import scatter
from . import tracer, tracer_trial, tracer_inverse as inverse

REPORTS = json.loads(Path(__file__).with_name("tracer.json").read_text())


@pytest.mark.parametrize("record", REPORTS, ids=lambda r: str(r["seed"]))
def test_release(record):
    if tracer_trial.experiment(record["level"], record["turn"]) != record:
        pytest.fail("Changed replay or source comparison")
    plus, minus = [r for r in record["reports"] if r["kind"] == "source"]
    assert plus["positive"] == minus["negative"] == 12
    assert [a[:2] for a in plus["timed"]] == [b[:2] for b in minus["timed"]]
    for r in (plus, minus):
        assert r["remaining"][0][0] == 800000
        # At fixed size the sign preparation changes the first return.
        interior = r["remaining"][0]
        first = next(
            n for n, (x, y) in enumerate(zip(interior, interior[1:]), 2) if y > x
        )
        assert first == (5 if record["turn"] == 1 else 3)
        assert all(0 <= x <= 10**6 for line in r["remaining"] for x in line)
        timed = {h: d for h, d, _ in r["timed"]}
        assert sorted(h for row in r["blind"] for h in row[0]) == sorted(timed)
        for (
            homes,
            words,
            hits,
            labels,
            spans,
            corners,
            value,
            coarse,
            tail,
            unsigned,
        ) in r["blind"]:
            assert words == hits == labels == spans == 1
            assert corners == [record["corner"]] and record["corner"] in unsigned
            assert all(value == (5 - 2 * r["b"]) * timed[h] for h in homes)
            if abs(value) <= 11:
                assert coarse == [value] and tail is None
            if abs(value) == 12:
                assert sorted(coarse) == [-12, 12] and tail is None
            if abs(value) >= 14:
                assert tail is not None
        if record["turn"] == 2:
            assert sorted(timed.values()) == list(range(3, 17))


def steady_inputs():
    # Direct five-entry dynamics for a corner-uniform sign environment.
    words = {(a, p): Q(1) for a, p in product((-1, 1), repeat=2)}
    pair = {a: (Q(1), Q(1)) for a in (-1, 1)}
    for _ in range(4):
        z = {a: Q(2, 5) * (2 * words[a, a] + words[a, -a] + sum(pair[a])) for a in pair}
        words = {(a, p): p * (z[-a] - words[-a, -p]) for a, p in words}
        pair = {a: (v - z[a], z[a] - u) for a, (u, v) in pair.items()}
        yield words, pair


def direct(a, word, sign):
    """Use exact local reflection, independent of the two-variable front recurrence."""
    disturbance = np.array(
        [0, 0, Q(sign, 2 if sign == 1 else 3) * word[0]], dtype=object
    )
    for n, (p, r) in enumerate(zip(word, word[1:]), 1):
        turn = a * (-1) ** (len(word) - n)
        row, pair = QUIET[n - 1]
        inputs = [row[turn, b] for b in (p, -r, turn - p + r)] + list(pair[turn])
        ordinary = np.tile(inputs, (3, 1))
        actual = ordinary.copy()
        actual[:, 0] += disturbance
        disturbance = r * (
            np.array(scatter(actual, 15))[:, 1] - np.array(scatter(ordinary, 15))[:, 1]
        )
    return disturbance


QUIET = list(steady_inputs())


def test_initial_bands():
    counts = []
    with ctx.workprec(128):
        for d in range(1, 5):
            n = 0
            for a, last in product((-1, 1), repeat=2):
                valid = {
                    p + (last,)
                    for p in product((-1, 1), repeat=d - 1)
                    if all(
                        abs(a * (-1) ** (d - i) - x + y) == 1
                        for i, (x, y) in enumerate(zip(p, p[1:] + (last,)), 1)
                    )
                }
                assert valid == set(inverse.sequences(a, last, d))
                for word, sign in product(valid, (-1, 1)):
                    n += 1
                    x, y, z = direct(a, word, sign)
                    common, extra = inverse.forecast(a, word, sign)
                    assert x == y and common.contains(x) and extra.contains(z - x)
                    w = abs(z - x) * Q(5, 2) ** (d - 1)
                    if sign == 1:
                        assert Q(45, 100) < w <= Q(1, 2)
                    else:
                        assert Q(33, 100) < w < Q(35, 100)
                    if d == 4:
                        assert x * x + y * y + z * z < Q(3, 100) ** 2
                        assert Q(335, 1000) < w < Q(48, 100)
            counts.append(n)
    assert counts == [8, 12, 20, 32]


def test_distance_errors():
    for d, sign in product(range(1, 32), (-1, 1)):
        for edge in ((43, 50) if sign == 1 else (32, 37)):
            true = 3 * Q(edge, 100) * Q(2, 5) ** (d - 1)
            for delta in (-1, 1):
                assert inverse.distances(true + Q(delta, 2**48), 3, 48) == (
                    [d * sign],
                    None,
                )
    assert inverse.distances(0, 3, 16)[1] is not None
    with pytest.raises(ValueError, match="scale"):
        inverse.distances(1, 0, 16)
    assert tracer.possibilities(1, Q(2, 5)) == []
    with pytest.raises(ValueError, match="reference"):
        tracer.possibilities(0, 0)
    x = np.full(3, arb(0, Q(1, 2**49)), dtype=object)
    assert tracer.strength(x).is_finite()


def test_distinct_repeated_words():
    # A finite stronger check with known last sign and clock reading.
    with ctx.workprec(128):
        for d, a, last in product(range(3, 8), (-1, 1), (-1, 1)):
            values = [
                inverse.forecast(a, w, sign)[0]
                for w in inverse.sequences(a, last, d)
                for sign in (-1, 1)
            ]
            for j, value in enumerate(values):
                assert all(
                    abs(value - previous) > Q(6, 10**8) for previous in values[:j]
                )


def test_negative_width():
    with pytest.raises(ValueError, match="width"):
        inverse.distances(-1, 3, 16)


def test_competing_approaches():
    stops = {}
    right = wrong = misses = 0
    for trial in REPORTS:
        for report in trial["reports"]:
            if not report.get("other"):
                continue
            sign = 5 - 2 * report["b"]
            score = report["joined"]
            assert score["corner"] == trial["corner"] and score["change"] == sign
            assert len(set(score["pair"])) == 2
            for other, scored in zip(report["other"], score["scored"], strict=True):
                home, d, arrival, lanes, options, stop = other
                j, first, clock, mean, errors, baseline = scored
                assert home == j and first == d and clock == [d] and mean
                assert errors == 0 and baseline > 0
                misses += baseline
                stops[stop] = stops.get(stop, 0) + 1
                if len(options) == 1:
                    if options == [sign * d]:
                        right += 1
                    else:
                        wrong += 1
                if arrival is None or arrival > d:
                    assert d == 5
    assert (right, wrong, misses) == (82, 10, 348)
    assert stops == dict(lanes=58, silent=2, range=4, clock=14, response=20)
