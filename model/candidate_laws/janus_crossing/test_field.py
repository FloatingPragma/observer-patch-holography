"""Independent checks for the masked Janus field experiment."""

from fractions import Fraction as F
from itertools import product
import json
from math import sqrt

import numpy as np
import pytest

from ..janus import law as janus, network
from . import aggregate, capacity, clock, field, law, locate, trial, reader


@pytest.mark.parametrize("index,name", [(0, "central"), (1, "toggle")])
def test_field_streams(index, name):
    saved = json.loads(locate.RECORD.read_text(encoding="utf-8"))
    _, source, batch = next(field.banks(name))
    masks = locate.setups()[index]
    actual = locate.release(source, batch, masks)
    assert actual == saved["batches"][name]
    groups = actual["scores"]["paired"]
    assert (
        groups["unique_single"]
        == groups["complete"]
        == groups["cycled_rejected"]
        == 240
    )
    assert (
        groups["counter_misses"]
        == groups["contrast_misses"]
        == groups["product_misses"]
        == 0
    )
    assert field.table()[2] == saved["moments"]
    assert capacity.information(masks[0]) < F(245, 100)
    assert capacity.accuracy_floor(masks[0]) > (F(77, 100), F(84, 100))[index]


def reset_words(books):
    return tuple(
        tuple(tuple(network.pole(p.q, p.w) for p in e.reply or ()) for e in b)
        for b in books
    )


@pytest.mark.parametrize("level", [0, 1])
def test_matched_resets(level):
    seed = 14620000
    source = clock.CENTRES if level else 1
    base = law.settle(level, seed, opening=0, launch=(1, 1 ^ source))
    different = law.settle(level, seed, opening=0, launch=(0, source))
    assert trial.signals(base) != trial.signals(different)
    assert reset_words(base) == reset_words(different)
    # A different axis in the real service must break this match.
    neighbour = trial.neighbours(level)[0][0]
    a, b = (
        janus.service(level, 0, neighbour, 0, q, 3)
        for q in (0, next(iter(network.frames.R[0])))
    )
    assert network.pole(a.q, a.w) != network.pole(b.q, b.w)
    # Confirm that a second home can read the same ordered directions.
    for h, adj in enumerate(trial.neighbours(level)):
        for t, e in enumerate(base[h][2:-1], 2):
            for j in adj:
                word = dict(base[j][t + 1].received)[h]
                assert word == e.reply


def dot(p, q):
    return network.side(p, q) / (1 if field.same_axis(p, q) else sqrt(5))


def test_kernel_against_poles():
    for p, q in product(field.PORTS, repeat=2):
        prob = 0.0
        for u in field.PORTS:
            a, b = janus.weight(q, u)
            x, y = janus.reports(p, q, u)
            if x * y == 1:
                prob += (a + b * sqrt(5)) / 40
        assert abs(2 * prob - 1 - dot(p, q)) < 1.0e-14


def test_sign_sum():
    # Integrate out every admissible first-sign path directly for three words.
    for ports in [(0,) * 9, tuple(range(9)), (2, 4, 0, 7, 9, 6, 6, 9, 11)]:
        signs, degree = field.ordered(np.array(ports).reshape((1, 3, 3)))
        coeff = signs[0] * 5.0 ** (-degree[0] / 2)
        for word in product((1, -1), repeat=3):
            weight = 0.0
            for bits in product((1, -1), repeat=6):
                x = [
                    bit
                    for i, s in enumerate(word)
                    for bit in (
                        bits[2 * i],
                        bits[2 * i + 1],
                        bits[2 * i] * bits[2 * i + 1] * s,
                    )
                ]
                weight += np.prod(
                    [
                        1 + x[i] * x[i + 1] * dot(ports[i], ports[i + 1])
                        for i in range(8)
                    ]
                )
            assert (
                abs(weight / 64 - np.prod(1 + coeff * np.array(word[1:]) * word[:-1]))
                < 1.0e-12
            )


def test_ordered_comparison():
    rng = np.random.default_rng(11663)
    masks = 1 - 2 * rng.integers(2, size=(20, 15, 9))
    degrees = rng.integers(1, 4, size=masks.shape[1:])
    answers = masks[3]
    values = np.log1p(answers * masks * 5.0 ** (-degrees / 2)).sum(axis=(1, 2))
    assert locate.decide(masks, answers, degrees) == (int(values.argmax()),)
    assert locate.choose([None, None]) == ()
    assert locate.choose([(4, 2), (4, 2), (3, 2)]) == (0, 1)
    assert locate.decide(masks, -answers, np.zeros_like(degrees)) == ()


def test_summed_word_likelihood():
    # Enumerate port triples directly instead of passing the end vector along.
    groups = {}
    for triple in product(field.PORTS, repeat=3):
        key = tuple(field.COORDS[list(triple)].sum(axis=0))
        groups.setdefault(key, []).append(triple)
    ids, vote, _ = field.table()
    assert len(groups) == len(ids) == 304
    examples = [(1, 1, 1), (3, 4, 5), (0, network.opp[0], 7), (2, 2, 9)]
    keys = [tuple(field.COORDS[list(t)].sum(axis=0)) for t in examples]
    raw = np.array(list(product(*(groups[key] for key in keys))))
    signs, degree = field.ordered(raw)
    kernel = signs * 5.0 ** (-degree / 2)
    patterns = np.array(list(product((-1, 1), repeat=3)))[:, None, :]
    observed = np.exp(
        aggregate.log_likelihood(patterns, np.array([[ids[k] for k in keys]]))
    )
    expected = np.prod(1 + kernel * patterns, axis=2).mean(axis=1)
    np.testing.assert_allclose(observed, expected, rtol=0, atol=1.0e-12)
    volume, before, _, _ = aggregate.weights()
    averages = before @ aggregate.kernel() @ before.T
    assert np.array_equal(np.sign(averages), vote)
    assert (
        abs(
            volume @ abs(averages) @ volume / 12**6
            - (field.table()[2][0] + field.table()[2][1] / sqrt(5)) / (5 * 12**6)
        )
        < 1.0e-14
    )


def test_information_certificate():
    # Floating Gram integration cross-checks the exact two moments.
    mass, before, _, _ = aggregate.weights()
    g = ((before @ aggregate.kernel()) * before).sum(axis=1)
    assert capacity.moments() == (F(49, 297), F(13451, 299475))
    for k, target in enumerate(capacity.moments(), 1):
        assert abs((g**k) @ mass / 1728 - float(target)) < 1.0e-14
    # Twice the binary relative entropy comparison, after clearing denominators.
    assert 56**14 * F(24, 79) ** 6 > F(272, 100) ** 49


def test_integer_error_certificate():
    # Use direct convolution at unrounded probabilities, including score ties.
    jump = np.zeros(25)
    for k, w in enumerate((12, 5, 2), 1):
        for s in (-1, 1):
            p = (15, 75, 125)[k - 1] * (1 + s * 5.0 ** (-k / 2)) / 432
            jump[12 + s * w] = p
            assert p <= capacity.upward(k, s) / capacity.SCALE <= p + 2.0e-9
    dist = np.ones(1)
    for i, bound in enumerate(capacity.error_curve(280)):
        exact = dist[i * 12] + 2 * dist[: i * 12].sum()
        assert exact <= bound / capacity.SCALE + 1.0e-14
        assert bound / capacity.SCALE < exact + 0.002
        dist = np.convolve(dist, jump)


def test_all_ordered_pairs():
    z = np.array(list(product(field.PORTS, repeat=3)))
    a, b = field.ends(z)
    assert set(field.compress(z)) == set(range(264))
    assert np.array_equal(
        field.alphabet()[0][field.compress(z)], np.stack((a, b), axis=1)
    )
    assert len({tuple(row) for row in field.totals(z)}) == 304
    # Compare all 12^6 possible pairs of field words to the direct detector.
    for start in range(0, len(z), 48):
        x = z[start : start + 48]
        first = x[:, 0, None]
        mid = x[:, 1, None]
        last = x[:, 2, None]
        other = z[:, 0]
        s = (
            field.SIDES[first, mid]
            * field.SIDES[last, other]
            * field.SIDES[z[:, 1], z[:, 2]]
        )
        k = (
            field.CROSS[first, mid]
            + field.CROSS[last, other]
            + field.CROSS[z[:, 1], z[:, 2]]
        )
        before = b[start : start + 48, None]
        assert np.array_equal(s, field.SIDES[before % 12, a % 12])
        assert np.array_equal(
            k, before // 12 + a // 12 + field.CROSS[before % 12, a % 12]
        )


def test_minimal_local_labels():
    z = np.array(list(product(field.PORTS, repeat=3)))
    # Neighbours with all three directions identical separate the 24 ends.
    signatures = {(tuple(field.SIDES[i]), r) for i in field.PORTS for r in range(2)}
    assert len(signatures) == 24
    labels = set(zip(*field.ends(z), strict=True))
    assert (
        len(
            {
                (
                    tuple(field.SIDES[l % 12]),
                    l // 12,
                    tuple(field.SIDES[r % 12]),
                    r // 12,
                )
                for l, r in labels
            }
        )
        == 264
    )
    # Check the premise about varying adjacent changes at fixed preparation
    # class on both types of address, and indeed on every address.
    near = trial.neighbours(1)
    signals = [reader.free(near, 0, 1 << i, 3) for i in range(80)]
    for h in range(80):
        pairs = {((x ^ y) >> h & 1, (y ^ z) >> h & 1) for x, y, z in signals}
        assert len(pairs - {(0, 0)}) >= 2


def test_summed_limits():
    assert aggregate.winner(np.array([-np.inf, -np.inf])) == ()
    assert aggregate.winner(np.array([-1400.0, -1400.000000001])) == (0, 1)
    assert aggregate.winner(np.array([-1400.0, -1400.1])) == (0,)


def test_block_separation():
    from . import panels

    masks = np.ones((80, 80, 9), dtype=int)
    hidden = np.full((80, 9), -3, dtype=int)

    def watch(proposals, observed, degree):
        assert observed.shape[1] == 6
        assert np.all(observed == 1) and np.all(degree == 0)
        return (0,)

    inputs = []
    for i in range(80):
        p = i // 20
        a, b = hidden.copy(), hidden.copy()
        for other in (p + 1, p - 1):
            a[panels.panel(other), :6] = 1
            b[panels.panel(other), :6] = 0
        a[panels.panel(p + 2), 7:] = 1
        inputs.append((a, b))
    results = panels.compare(masks, masks, inputs, watch)
    assert results["proposed"] == results["score"] == 80 * 40
    assert results["pooled"] == 4
    assert results["ties"] == 40
    assert panels.tail([results]) == 1


def test_forecast_swap():
    from . import panels

    records = json.loads(locate.RECORD.read_text(encoding="utf-8"))["batches"].values()
    for signal, w, l in (("x", 31, 26), ("y", 47, 20)):
        rows = [r["scores"]["panels"][signal] for r in records]
        assert sum(r["wins"] for r in rows) == w
        assert sum(r["losses"] for r in rows) == l
        assert sum(r["ties"] for r in rows) == 80 - w - l
        assert (panels.tail(rows) < F(1, 1000)) == (signal == "y")


def test_early_limits():
    from . import panels
    from math import factorial

    # Certify log(2)<.694 and e<2.7183 using the exponential series.
    assert sum(F(694, 1000) ** j / factorial(j) for j in range(8)) > 2
    upper = F(27183, 10000)
    assert (
        sum(F(1, factorial(j)) for j in range(10)) + F(11, 10 * factorial(10)) < upper
    )
    assert capacity.comparison_ceiling() < F(1972, 100000)
    assert 120 * capacity.comparison_ceiling() < F(237, 100)
    assert (18**90) * F(2, 19) ** 10 > upper**237
    # At .65 among twenty alternatives, information exceeds 1.31 nats.
    assert (13**65) * F(7, 19) ** 35 > upper**131
    # At .28 it exceeds .28 nats.
    assert F(28, 5) ** 7 * F(72, 95) ** 18 > upper**7
    for codes, *_ in locate.setups():
        for p in range(4):
            for direction in (1, -1):
                subset = codes[panels.panel(p), panels.panel(p + direction), :6]
                limit = capacity.ordered_information(subset)
                assert limit < F(131, 100)
                if (p, direction) in ((0, -1), (3, 1)):
                    assert limit < F(28, 100)
