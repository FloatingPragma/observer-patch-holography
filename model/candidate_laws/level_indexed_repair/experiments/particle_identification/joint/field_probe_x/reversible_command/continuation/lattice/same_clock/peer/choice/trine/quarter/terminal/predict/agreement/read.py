"""Predict a terminal reading and test which junction questions are necessary.

Method from Emad Mostaque, Intelligent Epistemology, Results 2–3
https://github.com/emad-ii/tfp/blob/38712be438c93e6f91ec6fb443898ebe425bacd3/proof/Edition/RelationalMethod.lean#L11-L96
The OPH sign identity, sharp bounds, controls and archive replay are our own.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

PARENT = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
TERMINAL = PARENT["TERMINAL"]
MENU = ((0, 3), (0, 5), (0, 6), (1, 1))
SIX = (0, 1, 2, 3, 4, 6)
SPLITS = (1, 2, 5, 6, 7)
# Incoming port codes for branches a,b,c. Arrival order can vary by setting.
PORTS = {1028: (5, 3, 4), 32674306: (4, 3, 5)}


def signs(prefix, ports):
    """First three receipts, indexed by local port. No ticket or setting input."""
    incoming = [k for k in prefix if 3 <= k % 8 <= 5]
    assert len(incoming) == 3 and all(k // 8 in (3, 5, 7) for k in incoming)
    by_port = {k % 8: -1 if k // 8 == 7 else 1 for k in incoming}
    assert set(by_port) == set(ports)
    return tuple(by_port[p] for p in ports)


def infer(training):
    """Bound the N click from signed triple histograms at the six settings."""
    assert set(training) == set(SIX)

    def mean(s, mask):
        rows = training[s]
        return F(sum(n * prod(z for i, z in enumerate(row) if mask & (1 << i))
                     for row, n in rows.items()), rows.total())

    # At N the ab pair is selected as at 3, the bc pair as at 6.
    assert all(mean(3, mask) == 0 for mask in (1, 2, 3))
    assert all(mean(6, mask) == 0 for mask in (4, 6))
    tau = -sum(mean(s, 7) for s in (0, 3, 4))
    assert abs(tau) <= 1
    # All eight probabilities (1 + x ac + tau abc)/8 must be nonnegative.
    radius = 1 - abs(tau)
    return tau, ((1 + tau - radius) / 8, (1 + tau + radius) / 8)


def forecast(tau, agreement):
    """Use just the frequency of a=c at setting 5 after the six-setting test."""
    assert abs(2 * agreement - 1) <= 1 - abs(tau)
    return (2 * agreement + tau) / 8


def censuses():
    """For each pole, the published strong control, original, and its reflection."""
    poles = [list(TERMINAL["Q"]["enroll"]("T", m)) for m in (False, True)]
    changed = list(PARENT["controls"](poles))[1]
    for tickets, low in zip(poles, changed, strict=True):
        base, control = Counter(2 * tickets), Counter(low)
        assert control.keys() <= base.keys()
        reflected = Counter({k: 2 * n - control[k] for k, n in base.items()})
        for weights in (control, base, reflected):
            assert weights.total() == 128 and min(weights.values()) >= 0
            assert all(v in SPLITS for v, _ in weights)
        yield control, base, reflected


def four_setting_probability(rows):
    """Input is junction triples on fresh copies only. 1 in the first slot means turned."""
    assert set(rows) == set(MENU)

    def average(setting, function):
        data = rows[setting]
        return F(sum(n * function(*row) for row, n in data.items()), data.total())

    return (1 + average((0, 3), lambda a, b, c: a + b + a*b)
            + average((0, 5), lambda a, b, c: a*c)
            + average((0, 6), lambda a, b, c: c + b*c)
            + average((1, 1), lambda a, b, c: a*b*c)) / 8


def separate_contexts(exterior, terminal):
    """Four pairs of censuses. Each needs a different set of questions to tell apart."""
    available = set(product(range(2), range(8))) - {(0, 7)}
    groups = []
    for mask in (3, 5, 6, 7):
        poles = [Counter((v, t) for v, t in product(range(8), repeat=2)
                         if ((v ^ t) & mask).bit_count() % 2 == p) for p in range(2)]
        assert tuple(map(terminal, poles)) == (F(1, 4), 0)
        groups.append({(f, s) for f, s in available
                       if exterior(poles[0], s, f) != exterior(poles[1], s, f)})
    assert groups == [{(0, 3), (1, 3), (1, 7)}, {(0, 5)}, {(0, 6)}, {(1, 1)}], groups


def wide_census(numerators, negative):
    """Use exactly 64 copies. Sign fixes the initial parity."""
    weights = Counter()
    scale = 64 // sum(map(abs, numerators))
    for v, z in enumerate(numerators):
        count, extra = divmod(scale * abs(z), 4)
        parity = (z < 0) ^ negative
        for t in range(8):
            if t.bit_count() % 2 == parity:
                weights[v, t] = count
        if extra:
            a, b, c = TERMINAL["Q"]["bits"](v)
            t = (c ^ 1 ^ negative) + 2*a + 4*b
            assert extra == 1 and t.bit_count() % 2 == parity
            weights[v, t] += 1
    assert weights.total() == 64
    return +weights


def seven_settings(exterior, terminal, junction):
    """Keep all seven original straight exterior distributions, allow the full writer."""
    endpoints = [(-1, 9, 21, -1, 1, -17, -5, 9), (3, -1, 2, 3, -3, -1, 2, -1)]
    original = sum((Counter(TERMINAL["Q"]["enroll"]("T", m)) for m in (False, True)), Counter())
    for z in endpoints:
        pooled = wide_census(z, False) + wide_census(z, True)
        for s, f in product(range(8), range(2)):
            assert exterior(pooled, s, f) == exterior(original, s, f)
    for negative in (False, True):
        base = Counter(TERMINAL["Q"]["enroll"]("T", negative))
        def triple_mean(s):
            rows = junction(base, s)
            return F(sum(n * prod(row) for row, n in rows.items()), rows.total())

        # All proper sign moments at N are zero by settings 3,5,6.
        for s in (3, 5, 6):
            rows = junction(base, s)
            for mask in range(1, 7):
                if mask & s == mask:
                    assert sum(n * prod(x for i, x in enumerate(row) if mask & (1 << i))
                               for row, n in rows.items()) == 0
        offset = triple_mean(1) - triple_mean(2) + triple_mean(4)
        assert offset == (-1 if negative else 1)*F(11, 8)
        lower, upper = (1 + max(-1, -2 - offset))/8, (1 + min(1, 2 - offset))/8
        for j, z in enumerate(endpoints):
            weights = wide_census(z, negative)
            for s in range(7):
                old = exterior(base, s)
                new = exterior(weights, s)
                assert old == new
            rows = {(f, s): junction(weights, s, f)
                    for f, s in MENU}
            prediction = four_setting_probability(rows)
            assert prediction == (lower, upper)[j ^ negative]
            assert terminal(weights) == prediction


def audit(lab):
    outside = TERMINAL["exterior"](lab)
    root, _, end, _ = TERMINAL["audit"](lab, outside)
    books = lab["records"]
    ports = PORTS[root]

    def record(v, t, s, flip=0):
        return books[f"{v}{t}{flip}{s}"]

    def exterior(weights, s, flip=0):
        rows = Counter()
        for (v, t), n in weights.items():
            trial = record(v, t, s, flip)
            rows[tuple(trial[u] for u in outside)] += n
        return rows

    def junction(weights, s, flip=0):
        rows = Counter()
        for (v, t), n in weights.items():
            prefix = bytes.fromhex(record(v, t, s, flip)[str(root)])[:4]
            rows[signs(prefix, ports)] += n
        return rows

    def terminal(weights):
        return F(sum(n for (v, t), n in weights.items() if
                     TERMINAL["observe"](bytes.fromhex(record(v, t, 7)[str(end)])) == 5),
                 weights.total())

    # Check the calibration and the sign identity on individual archive records.
    for v, t in product(range(8), repeat=2):
        triples = []
        for s in range(8):
            prefix = bytes.fromhex(record(v, t, s)[str(root)])[:4]
            row = signs(prefix, ports)
            assert row == tuple((-1) ** b for b in TERMINAL["Q"]["bits"](t ^ (v & s)))
            triples.append(prod(row))
        # Four context prediction and extremal inequality, tested on every ticket.
        one = Counter({(v, t): 1})
        rows = {(f, s): junction(one, s, f)
                for f, s in MENU}
        assert prod(next(iter(rows[1, 1]))) == triples[7]
        value = four_setting_probability(rows)
        assert value == terminal(one) == int(v == t)
        assert abs(triples[1] - triples[2] + triples[4] + triples[7]) == 2
        if v in SPLITS:
            assert sum(triples[s] for s in (0, 3, 4, 7)) == 0

    summaries = []
    plus, minus = censuses()
    for pole, variants in enumerate((plus, minus)):
        base = variants[1]
        expected = {s: exterior(base, s) for s in SIX}
        tau, bounds = infer({s: junction(base, s) for s in SIX})
        predictions = []
        for weights in variants:
            assert all(exterior(weights, s) == expected[s] for s in SIX)
            counts = junction(weights, 5)
            agree = F(sum(n for (a, _, c), n in counts.items() if a == c), counts.total())
            predicted = forecast(tau, agree)
            inputs = {(f, s): junction(weights, s, f) for f, s in MENU}
            assert four_setting_probability(inputs) == predicted
            predictions.append((agree, predicted))
        # Only now compare the predicted frequencies to the last observer's record.
        clicks = tuple(terminal(weights) for weights in variants)
        assert clicks == tuple(p for _, p in predictions)
        assert (min(clicks), max(clicks)) == bounds
        assert clicks[1] == F((1, 15)[pole], 64)
        summaries.append((bounds, tuple(predictions)))

    # The double census also preserves the original balanced exterior distributions.
    for s, flip in product(range(8), range(2)):
        balanced = exterior(plus[1] + minus[1], s, flip)
        for j in (0, 2):
            assert exterior(plus[j] + minus[j], s, flip) == balanced

    separate_contexts(exterior, terminal)
    seven_settings(exterior, terminal, junction)
    return root, end, tuple(summaries)


def check():
    labs = TERMINAL["archive"]()
    assert [lab["mount"] for lab in labs] == [[4, 1], [5, 1], [6, -1]]
    return tuple(audit(lab) for lab in labs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for result in check():
        j, t, summary = result
        print(f"{j} to {t}: four settings sufficient and necessary on 64 tickets")
        for pole, (bounds, predictions) in zip(("T+", "T-"), summary, strict=True):
            print(f"  {pole}, five splits: {bounds[0]} to {bounds[1]}, "
                  f"original {predictions[1][1]}")
        print("  all splits, seven straight settings fixed: T+ 0 to 13/64, T- 3/64 to 1/4")
