"""One terminal sign estimates the six occupied-median shell means."""

from fractions import Fraction as F
import json

import numpy as np

from . import median_bit


def questions(charge):
    """Give the query address and the vacancy/upper forecasts in thirds."""
    options, ask, left, share, _ = median_bit.menu(charge)
    row = np.arange(len(ask))
    when_vacant = np.where(ask >= 0, left, share == 1).astype(int)
    when_upper = np.where(ask >= 0, ~left, share == 1).astype(int)
    return ask, options[row, when_vacant], options[row, when_upper]


def vacancy_score(odd, a):
    """a is the independent reference's probability of an upper."""
    if 2 * a == 1:
        raise ValueError("unpolarized reference")
    return (2 * odd - 1 + a) / (2 * a - 1)


def predictions(name, stop, a):
    """Expected centred sign score, including zero for all skipped questions."""
    record = json.loads(median_bit.OUT.read_text())
    panel = record[name][str(stop)]
    return [
        [F(x - y, 2 * record["unit"]) * (2 * a - 1) for x, y in zip(s, g, strict=True)]
        for s, g in zip(panel["shells"], panel["charge_only_uniform"], strict=True)
    ]


if __name__ == "__main__":
    for name in "NP":
        for a in (F(1, 2), F(2, 3), F(1)):
            print(name, a, [round(float(x[0]), 9) for x in predictions(name, 11, a)])
