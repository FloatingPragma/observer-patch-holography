"""Recover appointment inequalities and predict the next closing loads.

Each arm is scored on its own delivered history. Neither the next opening
meters nor the requested order nor the realized split enters predict().
"""

from dataclasses import dataclass
from fractions import Fraction
import json

import numpy as np

from ..chime import memory, sphere
from . import packet

MODELS = ("reply", "thread", "odd")
HALF = Fraction(1, 2)


def edges(info):
    slots = memory.chart(info)[2]
    ballot = info["ballots"]
    data = {}
    for i, peers in enumerate(info["neighbors"]):
        for j, s in zip(peers, slots[i], strict=True):
            if i < j:
                data[i, j] = int(s)
    # Rank from the original ballot alone, independent of the first slot lists.
    return {
        pair: data[pair]
        for pair in sorted(
            data,
            key=lambda e: sorted((ballot[e[0]], ballot[e[1]]), reverse=True),
            reverse=True,
        )
    }


def coefficients(edge, loads, hand, close):
    """Each entry gives intercept and debit slopes (even, odd)."""
    if np.any((loads != 1) & (hand != 0)):
        raise ValueError("read at a nonsingle")
    curves = {}
    for (i, j), e in edge.items():
        d = int(loads[i]) - int(loads[j])
        a, b = int(hand[i]), int(hand[j])
        curves[i, j] = (
            d * Fraction(float(close[e])) - abs(d) * HALF,
            abs(d) * (a + b),
            d * (b - a),
        )
    return curves


def predict(curves, loads, kind, factor=HALF):
    column = 2 if kind == "odd" else 1
    if kind == "thread":
        factor = 0
    order = sorted(
        curves, key=lambda e: curves[e][0] - factor * curves[e][column], reverse=True
    )
    mean = np.array(loads, dtype=float)
    visits = [[] for _ in loads]
    for i, j in order:
        visits[i].append(j)
        visits[j].append(i)
        mean[i] = mean[j] = (mean[i] + mean[j]) / 2
    return order, np.array(visits), mean


def constraints(curves, actual, key, t):
    """For each adjacent slot require offset >= b * slope, strict on a ballot reversal."""
    rank = {p: r for r, p in enumerate(curves)}
    for i, row in enumerate(actual.tolist()):
        for j, k in zip(row, row[1:]):
            p = tuple(sorted((i, j)))
            q = tuple(sorted((i, k)))
            a, b, c = (x - y for x, y in zip(curves[p], curves[q], strict=True))
            yield (a, b, c, rank[p] > rank[q], [key, t, i, j, k])


def interval(rows, column):
    lower = (Fraction(0), False, None)
    upper = None
    impossible = None
    for row in rows:
        a, s, strict, tag = row[0], row[column], row[3], row[4]
        if not s:
            if a < 0 or (a == 0 and strict):
                impossible = tag
            continue
        cut = (a / s, strict, tag)
        if s < 0 and cut[:2] > lower[:2]:
            lower = cut
        if s > 0 and (
            upper is None
            or cut[0] < upper[0]
            or (cut[0] == upper[0] and strict and not upper[1])
        ):
            upper = cut
    empty = impossible is not None or (
        upper is not None
        and (lower[0] > upper[0] or (lower[0] == upper[0] and (lower[1] or upper[1])))
    )

    def bound(x):
        if x is None:
            return None
        return dict(value=float(x[0]), exact=str(x[0]), strict=x[1], witness=x[2])

    def fits(x):
        return (
            not empty
            and x >= lower[0]
            and (x != lower[0] or not lower[1])
            and (upper is None or x < upper[0] or (x == upper[0] and not upper[1]))
        )

    return dict(
        empty=empty,
        lower=bound(lower),
        upper=bound(upper),
        constant_contradiction=impossible,
        zero=fits(0),
        half=fits(HALF),
    )


def noise(native, words):
    """Observed forecast error and its predictable squared variation.

    In reverse service order pull each final-home readout through the later
    averaging maps. Each odd split has a fresh signed innovation ±1/2.
    """
    order, visits, _ = native
    weights = np.eye(len(visits))
    error = np.zeros(len(visits))
    variance = np.zeros_like(error)
    for i, j in reversed(order):
        w = int(words[i, visits[i].tolist().index(j)])
        a, b, x = w // 27, w // 9 % 3, w // 3 % 3
        impulse = (x - (a + b) / 2) * (weights[:, i] - weights[:, j])
        error += impulse
        variance += impulse**2
        weights[:, i] = weights[:, j] = (weights[:, i] + weights[:, j]) / 2
    return error, variance


@dataclass
class Trial:
    loads: np.ndarray
    hand: np.ndarray
    mismatch: np.ndarray
    predicted: np.ndarray
    actual: np.ndarray
    variance: np.ndarray
    changed: np.ndarray


def extract(info):
    return (
        sphere._codes(info)
        .reshape(len(info["faces"]), info["passes"], 3)
        .transpose(1, 0, 2)
    )


def forecasts(key, info, tape, signs, arm):
    edge = edges(info)
    words = extract(info)
    cuts = []
    trials = []
    if len(words) and not np.array_equal(tape["lab"][0], info["partners"]):
        raise ValueError("wrong ballot opening")
    for t in range(1, len(words)):
        loads = words[t - 1, :, -1].astype(int) // 3 % 3
        hand = signs[t - 1]
        curves = coefficients(edge, loads, hand, tape["close"][t - 1])
        models = {kind: predict(curves, loads, kind) for kind in MODELS}
        # First reveal the next local orders, then the next words.
        visits = tape["lab"][t]
        if not np.array_equal(models[arm][1], visits):
            raise ValueError("native predicted order disagrees")
        cuts.extend(constraints(curves, visits, key, t + 1))
        actual = words[t, :, -1].astype(int) // 3 % 3
        err, var = noise(models[arm], words[t])
        np.testing.assert_array_equal(actual - models[arm][2], err)
        mismatch = np.stack(
            [np.any(m[1] != visits, axis=1) for m in models.values()], axis=1
        )
        means = np.stack([m[2] for m in models.values()], axis=1)
        changed = np.any(models["reply"][1] != models["thread"][1], axis=1)
        trials.append(Trial(loads, hand, mismatch, means, actual, var, changed))
    return trials, cuts


def summary(trials, cuts, arm):
    result = dict(
        predicted_writes=len(trials),
        adjacent=len(cuts),
        even=interval(cuts, 1),
        odd=interval(cuts, 2),
    )
    if not trials:
        return result
    t = Trial(
        *(
            np.concatenate([getattr(r, k) for r in trials])
            for k in Trial.__dataclass_fields__
        )
    )
    truth = t.predicted[:, MODELS.index(arm), None]

    def stats(mask):
        return dict(
            n=int(mask.sum()),
            misses=t.mismatch[mask].sum(0).tolist(),
            sse=((t.predicted[mask] - t.actual[mask, None]) ** 2).sum(0).tolist(),
            separation=((t.predicted[mask] - truth[mask]) ** 2).sum(0).tolist(),
            changed_means=(t.predicted[mask] != truth[mask]).sum(0).tolist(),
            innovation_variation=float(t.variance[mask].sum()),
        )

    result["groups"] = {
        name: stats(mask)
        for name, mask in dict(
            all=t.loads >= 0,
            unread=t.hand == 0,
            minus=t.hand == -1,
            plus=t.hand == 1,
            vacancy=t.loads == 0,
            double=t.loads == 2,
            responding=t.changed,
            unchanged=~t.changed,
            unread_responding=t.changed & (t.hand == 0),
        ).items()
    }
    return result


def compare(a, b):
    """First reported differences only. Do not extend a halted arm."""
    _, ia, ta, ha = a
    _, ib, tb, hb = b
    n = min(ia["passes"], ib["passes"])
    wa, wb = extract(ia)[:n], extract(ib)[:n]
    out = {"shared_writes": n}
    for k in ("initial_loads", "neighbors", "ballots"):
        if ia[k] != ib[k]:
            raise ValueError("mismatched starts")
    for name, x, y in [
        ("appointments", ta["lab"], tb["lab"]),
        ("words", wa, wb),
        ("loads", wa[:, :, -1] // 3 % 3, wb[:, :, -1] // 3 % 3),
        ("hand", ha, hb),
    ] + [(k, ta[k], tb[k]) for k in ("close", "lo", "hi", "rate")]:
        diff = np.argwhere(x[:n] != y[:n])
        if len(diff):
            index = tuple(diff[0])
            out[name] = dict(
                write=int(index[0]) + 1,
                at=list(map(int, index[1:])),
                reply=x[index].item(),
                thread=y[index].item(),
            )
        else:
            out[name] = None
    return out


def relay(info, tape, h):
    """Retrospective detail for the first different load. Addresses are zero-based."""
    words = extract(info)
    prior = words[1, :, -1].astype(int) // 3 % 3
    index = edges(info)
    curves = coefficients(index, prior, h[1], tape["close"][1])
    offer = index[5, 19]
    seam = index[1, 5]
    return dict(
        preceding_write=2,
        prior_loads=prior.tolist(),
        prior_signs=h[1].tolist(),
        incoming_c=float(tape["close"][1, offer]),
        predicted_at_1=[float(predict(curves, prior, k)[2][1]) for k in MODELS],
        third={
            str(i): dict(peers=tape["lab"][2, i].tolist(), words=words[2, i].tolist())
            for i in (19, 5, 1)
        },
        closing_1_5=float(tape["close"][2, seam]),
        opening_1_5=float((tape["lo"][3, seam] + tape["hi"][3, seam]) / 2),
    )


def report():
    starts = {arm: list(packet.load(control=arm == "thread")) for arm in MODELS[:2]}
    result = dict(models=list(MODELS))
    for arm, dataset in starts.items():
        samples = {}
        for key, info, tape, hand in dataset:
            trials, cuts = forecasts(key, info, tape, hand, arm)
            samples[key] = trials, cuts
        rows = {}
        for name, keys in [
            ("identify", packet.KEYS[:3]),
            ("transfer", packet.KEYS[3:]),
        ] + [(k, [k]) for k in packet.KEYS]:
            trials = [z for k in keys for z in samples[k][0]]
            cuts = [z for k in keys for z in samples[k][1]]
            rows[name] = summary(trials, cuts, arm)
        result[arm] = rows
    result["first"] = {
        a[0]: compare(a, b) for a, b in zip(*starts.values(), strict=True)
    }
    first = next(k for k, v in result["first"].items() if v["loads"] is not None)
    result["relay"] = {
        "start": first,
        **{
            arm: relay(info, tape, h)
            for arm, rows in starts.items()
            for k, info, tape, h in rows
            if k == first
        },
    }
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
