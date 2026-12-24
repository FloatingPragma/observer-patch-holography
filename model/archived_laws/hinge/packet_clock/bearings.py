"""Calibrate three emitters on an anonymous patch, then withhold all new lane records."""

from collections import Counter
import json
from pathlib import Path
from random import Random

import numpy as np

from ..screen import Screen
from .azimuth import ORDERS, axes, bearing, calibrate, difference, filtered
from .blind_ranges import reconstruct
from .field import unfold
from .front import prepare
from .ranging import signature
from .rings import SITES
from .survey_panel import links, measured

SEED = 14130218


def trial(s, patch, tree, homes, orders, seed):
    setup, _, frame, digest = prepare(s, patch, seed)

    def receive(ids):
        book, _ = measured(s, setup, ids, tree, digest, stop=30)
        return [book[:, h, list(order)] for h, order in zip(homes, orders)]

    return receive, digest, frame


def register(s, patch, tree, homes, orders):
    receive, digest, frame = trial(s, patch, tree, homes, orders, SEED)
    symbols = {}
    table = []
    reports = []
    for i, h in enumerate(homes):
        streams = receive([h])
        reports.append([filtered(x[1::2]) for x in streams])
        row = []
        for j, x in enumerate(streams):
            pair = None if i == j else signature(x[1::2].sum(axis=1))
            row.append(None if pair is None else symbols.setdefault(pair, len(symbols)))
        table.append(row)
    ranges, count = reconstruct(table)
    coords, anchors = axes(ranges)
    cases, shared = calibrate(coords, {i: reports[i] for i in anchors})
    return (
        coords,
        anchors,
        cases,
        dict(
            frame=frame,
            sha256=digest.hexdigest(),
            registrations=count,
            anchors=[homes[i] for i in anchors],
            shared=shared,
            local=[len(a) for a in cases],
        ),
    )


def predict(options, deltas):
    predictions = [sum(setting.predict(d) for d in deltas) for setting in options]
    if not predictions or any(
        not np.array_equal(x, predictions[0]) for x in predictions
    ):
        return None
    return predictions[0]


def locate(options, lanes):
    answers = {bearing(lanes, setting.starts) for setting in options}
    return next(iter(answers)) if len(answers) == 1 else None


def score(receive, homes, coords, anchors, cases):
    counts = Counter()
    for i, h in enumerate(homes):
        forecasts = [
            predict(opts, [difference(coords[i], x)]) for x, opts in zip(coords, cases)
        ]
        kind = "anchor" if i in anchors else "withheld"
        for j, book in enumerate(receive([h])):
            observed = filtered(book[1::2])
            predicted = forecasts[j]
            counts[kind] += 1
            if predicted is None:
                counts["tied"] += 1
            else:
                counts[kind + "_right"] += int(np.array_equal(predicted, observed))
                counts["swapped_match"] += int(
                    np.array_equal(predicted, observed[:, [1, 0, 2]])
                )
                counts["scalar_match"] += int(
                    np.array_equal(predicted.sum(axis=1), observed.sum(axis=1))
                )
            if i == j:
                continue
            d = difference(coords[i], coords[j])
            n = max(abs(d[0]), abs(d[1]), abs(sum(d)))
            raw = book[(i + j) % 2 :] * ((-1) ** i * (j + 11))
            answers = [
                a for r in (0, 1) if (a := locate(cases[j], raw[r::2])) is not None
            ]
            fixed = locate(cases[j], book[1::2])
            if n >= 3:
                counts["eligible"] += 1
                counts["known_parity"] += int(fixed == d)
                counts["both_parities"] += int(answers == [d])
                counts["ambiguous"] += int(len(answers) > 1)
                counts["wrong"] += int(len(answers) == 1 and answers[0] != d)
            else:
                counts["short_accept"] += int(bool(answers))
    return dict(counts)


def revisit(receive, homes, coords, cases):
    aliases = json.loads(Path(__file__).with_name("blind_ranges.json").read_text())[
        "collisions"
    ]["19"]
    counts = Counter()
    for pair, v in aliases.items():
        receivers = [homes.index(int(h)) for h in pair.split("-")]
        measurements = []
        for sign in (-1, 1):
            ids = [h for h, a in zip(SITES, v) if a == sign]
            forecasts = [
                (
                    predict(
                        cases[j],
                        [difference(coords[homes.index(h)], coords[j]) for h in ids],
                    )
                    if ids
                    else np.zeros((11, 3), dtype=object)
                )
                for j in receivers
            ]
            book = receive(ids)
            actual = [filtered(book[j][1::2]) for j in receivers]
            measurements.append(actual)
            counts["vectors"] += sum(
                int(np.array_equal(x, y)) for x, y in zip(actual, forecasts)
            )
        for a, b in zip(*measurements):
            counts["resolved"] += int(not np.array_equal(a, b))
            counts["same_sum"] += int(np.array_equal(a.sum(axis=1), b.sum(axis=1)))
    return dict(counts)


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    patch = unfold(s, SITES[0], 42)
    tree = links(s, SITES)
    rng = Random(SEED + 1)
    homes = list(SITES)
    rng.shuffle(homes)
    orders = [rng.choice(ORDERS) for _ in homes]
    coords, anchors, cases, cal = register(s, patch, tree, homes, orders)
    receive, digest, frame = trial(s, patch, tree, homes, orders, SEED + 2)
    scores = score(receive, homes, coords, anchors, cases)
    other, sha, code = trial(s, patch, tree, homes, orders, SEED + 3)
    aliases = revisit(other, homes, coords, cases)
    return dict(
        calibration=cal,
        homes=homes,
        test=dict(frame=frame, sha256=digest.hexdigest(), scores=scores),
        aliases=dict(frame=code, sha256=sha.hexdigest(), scores=aliases),
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
