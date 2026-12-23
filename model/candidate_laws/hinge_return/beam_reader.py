"""What the two calibrated detector records determine about the prepared source."""

from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

import numpy as np

MIRROR = "031425"


def matchings(items="012345"):
    if not items:
        yield ""
        return
    for j in items[1:]:
        for rest in matchings(items[1:].replace(j, "")):
            yield items[0] + j + rest


def panel(pairs):
    return {
        tuple(sorted(int(pairs[2 * i + b]) for i, b in enumerate(bits))): (-1)
        ** sum(bits)
        for bits in product(range(2), repeat=3)
    }


def rank(rows):
    echelon = {}
    for row in rows:
        x = np.array([Q(i) for i in row], dtype=object)
        for i, v in enumerate(x):
            if v:
                if i not in echelon:
                    echelon[i] = x / v
                    break
                x -= v * echelon[i]
    return len(echelon)


def tomography(records):
    masks = list(records)
    pairs = np.array(
        [[int(a in k and b in k) for k in masks] for a, b in combinations(range(6), 2)],
        dtype=object,
    )
    contrasts = np.array(
        [[panel(m).get(k, 0) for k in masks] for m in matchings()], dtype=object
    )
    assert (
        rank(pairs) == 15 and rank(contrasts) == 5 and not (contrasts @ pairs.T).any()
    )
    words = np.stack([records[k] for k in masks])
    power = (words[:, 0] ** 2).sum(axis=-1)
    centre = (power @ np.arange(6)) / power.sum(axis=1)
    rows = []
    for n in range(3, 7):
        lanes = words[:, 0, :n]
        total = lanes.sum(axis=-1)
        single = lanes.reshape(len(masks), -1)
        both = words[:, :, :n].reshape(len(masks), -1)
        extra = np.hstack([single, power[:, 2:3]])
        rows.append([rank(contrasts @ a) for a in (total, single, both, extra)])
    direct = words[:, 0, 4, 0]
    return dict(
        ranks=rows,
        individual=[
            len(set(x)) for x in (direct, words[:, 0, 4].sum(axis=-1), power[:, 4])
        ],
        gap=str(min(abs(x - y) for x, y in combinations(direct, 2))),
        power_centre=list(map(str, (min(centre), max(centre)))),
    )


def identify(calibration, prompt, late):
    if not prompt:
        return []
    return [k for k, x in calibration.items() if x * prompt == late]


def validate(table, trial):
    rng = Random(14130203)
    rng.shuffle(trial)
    scores = []
    for arm in (0, 1):
        lookup = {k: response[arm, 4, 0] for k, response in table.items()}
        ties = correct = predictions = 0
        for samples, truth, hidden in trial:
            gain = rng.randint(2, 1000) * rng.choice([-1, 1])
            prompt, late = samples[arm]
            answers = identify(lookup, gain * prompt, gain * late)
            if len(answers) > 1:
                ties += 1
                continue
            if len(answers) == 1:
                choice = answers[0]
                # The second route changes handedness. Reflect the side lanes.
                forecast = table[choice][1 - arm][:, [0, 2, 1]]
                predictions += int(np.array_equal(forecast, truth[1 - arm]))
                correct += int(choice == hidden)
        scores.append(dict(ties=ties, correct=correct, predictions=predictions))
    return scores
