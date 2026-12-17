"""One-use supporting comparison for the moving polar information area."""

import json
from fractions import Fraction as F
from math import log

import numpy as np
from scipy.stats import entropy

from ..ports import channel
from ..skystress import sorter
from . import balls, report, sky

SEED = 202612171223
N = 1 << 25
B = F(9, 32)
COINS = (467, 617, 137)  # private limits for blank, A, C, out of 640
DRAWS = 640
T0 = F(4, 5)


def apparatus():
    # After the read, park at D, clearing C on each sharp endpoint.
    for pos in range(4):
        order = list(range(6))
        order[0], order[pos] = order[pos], order[0]
        parked = sky.product(sky.permutation(order))[:, pos]
        assert abs(abs(parked[0]) - 1) < 1e-12
    # Test both fair outcomes and the reset with the ready U stock.
    v = channel.ket([0, 1, 0])
    turn = channel.apply(v, (0, 1), 1)
    assert abs(channel.position(turn, 0) - 0.5) < 1e-12
    for start in (v, channel.apply(channel.ket([1, 0, 0]), (0, 1), 2)):
        assert abs(channel.position(start, 1) - 1) < 1e-12
    words = [(0, 0, 0), *((1, i, j) for i in range(2) for j in range(2))]
    transcripts = [report.send(w) for w in words]
    assert len(set(transcripts)) == 5
    assert all(w[1::2] == (0, 0, 0) for w in transcripts)
    return {
        "receiver": sky.s.SHORT + report.R,
        "preparation": report.ready((1, 1)),
        "thresholds": COINS,
        "reject": 1024 - DRAWS,
        "transcripts": transcripts,
        "mean_coin_draws": 10 * 1024 / DRAWS,
    }
