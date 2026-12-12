"""Nested reports at observer 0 and a late choice at its partner's probe."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from math import acos, log, pi, sqrt
from pathlib import Path

import numpy as np

from .. import read as ball
from ..delivery import read as channel

HERE = Path(__file__).resolve().parent
START = ball.opening(pi / 2)
REF = ball.twin(START, n=1)[0]
UNIT = ball.IDENTITY
ODD = np.array([0, 1, -1, 0]) / sqrt(2)
rnd = ball.rounded


def signs(a):
    return np.array([np.trace(axis @ a).real for axis in ball.PAULI])


def report(g):
    a = ball.marginal(g)
    u = float(a.trace().real)
    v = signs(a)
    r = float(np.linalg.norm(v))
    assert r < u + 1e-12
    if u < 1e-12:
        return dict(u=0, v=[0] * 3, maximum=0)
    hand = ball.calibrated(g / sqrt(u), REF)
    assert abs(hand**2 - (1 - (r / u) ** 2)) < 1e-10
    return dict(
        u=rnd(u),
        v=ball.vector(v),
        axes=[ball.vector([(u + z) / 2, (u - z) / 2]) for z in v],
        maximum=rnd(u - r),
        minimum_start=rnd(u + r),
        emit=rnd(-log(u + r)),
        receive=rnd(-log(u - r)) if u - r > 1e-12 else None,
        hand=rnd(hand),
    )


def visit(g, angle, change=UNIT):
    """Probe starts in colour 1. No renormalization after either result."""
    np.testing.assert_allclose(change.conj().T @ change, UNIT, atol=1e-12, rtol=0)
    parts = [g @ change @ k.T for k in ball.analyser(angle, 0)]
    np.testing.assert_allclose(
        sum(map(ball.marginal, parts)), ball.marginal(g), atol=1e-12, rtol=0
    )
    return parts


def synthesize(g, target):
    """Construct any dominated report with two opposite filters."""
    a = ball.marginal(g)
    for m in [target, a - target]:
        if np.linalg.eigvalsh(m).min() < -1e-12:
            raise ValueError("Outside this word's continuation cone")
    inverse = np.linalg.pinv(g, rcond=1e-12)
    weights, axes = np.linalg.eigh(inverse @ target @ inverse.conj().T)
    assert min(weights) > -1e-11 and max(weights) < 1 + 1e-11
    h, k = [2 * acos(sqrt(w)) for w in np.clip(weights[::-1], 0, 1)]
    mid, loss1 = visit(g, h, axes)
    end, loss2 = visit(mid, k, ball.X)
    np.testing.assert_allclose(ball.marginal(end), target, atol=1e-12, rtol=0)
    return end, [loss1, loss2], [h, k]


def interval(g, end, losses):
    a = ball.marginal(g)
    b = ball.marginal(end)
    loss = sum(map(ball.marginal, losses))
    np.testing.assert_allclose(loss, a - b, atol=1e-12, rtol=0)
    # Two independent attempts with every pair of rejected labels retained.
    odd = sum(
        np.linalg.norm(ODD @ np.kron(left, right)) ** 2
        for left in losses
        for right in losses
    )
    four = loss.trace().real ** 2 - signs(loss) @ signs(loss)
    assert abs(4 * odd - four) < 1e-12
    return dict(
        losses=list(map(report, losses)),
        end=report(end),
        both_lost_and_odd=rnd(odd),
        squared_local=rnd(4 * odd / a.trace().real ** 2),
    )


def continuation(g, target):
    end, lost, angles = synthesize(g, target)
    return dict(angles=ball.vector(angles), **interval(g, end, lost))


def fixed_fraction(g, weight, axes):
    """Equal filters leave the first detector frame free. Specify it physically."""
    angle = 2 * acos(sqrt(weight))
    mid, first = visit(g, angle, axes)
    end, last = visit(mid, angle, ball.X)
    np.testing.assert_allclose(
        ball.marginal(end), weight * ball.marginal(g), atol=1e-12, rtol=0
    )
    return dict(angles=ball.vector([angle, angle]), **interval(g, end, [first, last]))


def balance(split):
    g = START
    losses = []
    n = 2 if split else 1
    for i in range(2 * n):
        g, loss = visit(g, pi / 2 if split else 2 * pi / 3, ball.X if i == n else UNIT)
        losses.append(loss)
        if i + 1 == n:
            mid = report(g)
    return dict(visits=2 * n, middle=mid, **interval(START, g, losses))


def write(g, label, middle):
    """An already recorded probe value enters the two electric exchanges."""
    terms = {(label, 5, 3): g}
    for i in range(2):
        out = defaultdict(lambda: np.zeros((2, 2), complex))
        for (j, w, f), packet in terms.items():
            phase = channel.phases()[j] if middle and i else 1
            step = channel.swap_term(j, w, f)
            assert step.collar is None
            out[j, w, f] += phase * packet / sqrt(2)
            out[step.left, step.right, step.flux] += (
                1j * phase * step.amplitude * packet / sqrt(2)
            )
        terms = out
    result = np.zeros((2, 2, 2), complex)
    for (j, w, f), packet in terms.items():
        assert f - 3 == channel.CHARGE_THIRDS[j] - 1 == -3 - channel.CHARGE_THIRDS[w]
        assert f in (3, -1)
        result[int(f == -1)] += ball.marginal(packet)
    np.testing.assert_allclose(result.sum(axis=0), ball.marginal(g), atol=1e-12, rtol=0)
    return result


def message(pair, signals, reverse, middle, stopped=False):
    labels = (2, 1) if reverse else (1, 2)
    # Probe reports remain distinct even when they leave the same flux.
    joint = np.array([write(g, j, middle) for g, j in zip(pair, labels, strict=True)])
    np.testing.assert_allclose(joint.sum(axis=(0, 1)), UNIT / 2, atol=1e-12, rtol=0)
    z = joint.diagonal(axis1=2, axis2=3).real
    emitted = z[:, 1].sum(axis=-1)
    hit = 0 if stopped else emitted.sum()
    return dict(
        sent_by_outcome=ball.vector(emitted),
        joint_Z=[[ball.vector(row) for row in outcome] for outcome in z],
        home=[ball.vector(hit * line) for line in signals],
    )


def dilution(g, scalar):
    """Remove 3/16 from each arm or half from each. Measure the output."""
    _, _, right = np.linalg.svd(g)
    low, high = (1 / 2, 1 / 2) if scalar else (2 / 5, 4 / 7)
    mid, first = visit(g, 2 * acos(sqrt(low)), right.conj().T)
    end, last = visit(mid, 2 * acos(sqrt(high)), ball.X)
    return end, interval(g, end, [first, last])


def angular(pairs):
    # Independent remote heralds and the two home signs, on fresh trials.
    a, b = map(ball.marginal, pairs)
    both = np.kron(a, b)
    rate = both.trace().real
    tables = []
    for x, y in [(ball.X, ball.Y), (ball.Y, ball.X)]:
        tables.append(
            np.array(
                [
                    [
                        (np.kron(UNIT + i * x, UNIT + j * y) @ both).trace().real / 4
                        for j in [1, -1]
                    ]
                    for i in [1, -1]
                ]
            )
        )
    value = np.array([1, -1]) @ (tables[0] - tables[1]) @ np.array([1, -1])
    return dict(
        both=rnd(rate),
        XY_YX=[[ball.vector(line) for line in table] for table in tables],
        signed=rnd(value),
        angular_area=rnd(value / rate),
    )


def expansion():
    starts, setup = [], []
    for axis in [ball.X, ball.Y]:
        g, lost, angles = synthesize(START, (6 * UNIT + axis) / 16)
        starts.append(g)
        setup.append(dict(angles=ball.vector(angles), **interval(START, g, lost)))
    records = dict(setup=setup, initial=angular(starts))
    for name, scalar in [("equal_loss", False), ("equal_fraction", True)]:
        ends, histories = zip(*(dilution(g, scalar) for g in starts), strict=True)
        records[name] = dict(histories=list(histories), final=angular(ends))
    return records


def record(root=None):
    src = channel.panel(root)
    signals = np.array(
        [[float(Fraction(x)) for x in line] for line in src["pulse_minus_blank"]]
    )
    records = []
    for name, h in [("2pi/3", 2 * pi / 3), ("pi/3", pi / 3)]:
        pair = visit(START, h)
        kept, lost = pair
        b = ball.marginal(lost)
        w = b.trace().real
        records.append(
            dict(
                angle=name,
                first=interval(START, kept, [lost]),
                terminal_half=continuation(lost, b / 2),
                same_weight=fixed_fraction(START, w, UNIT),
                stationary_half=fixed_fraction(kept, 1 / 2, UNIT),
                transverse=continuation(kept, (UNIT + (ball.X + ball.Y) / 3) / 16),
                omitted=message(pair, signals, False, False),
                inserted=message(pair, signals, False, True),
                reassigned=message(pair, signals, True, True),
                stopped=message(pair, signals, False, True, stopped=True),
            )
        )
    return dict(
        **src,
        start=report(START),
        returns=[balance(s) for s in (False, True)],
        tests=records,
        expansion=expansion(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2, allow_nan=False))
