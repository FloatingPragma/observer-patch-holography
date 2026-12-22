"""Retrospective one-corner test. The fit sees only two origin labels."""

import json
from math import sqrt

import numpy as np

from . import settle as s


def answers():
    for (level, arm, power, side), data, _ in s.load():
        if power != 17:
            continue
        header = json.loads(data["header"].item())
        if 0 not in header["faces"][0]:
            raise ValueError("corner absent from 0's packet")
        q = data["rates"][:, 0]
        yield (level, arm, side), (2 * q[:, 1] - 3 * q[:, 3]) / 5


def predict(first, second):
    if abs(first) <= 1e-9:
        return None
    factor = 1 + second / first
    previous, last = first, second
    result = []
    for _ in range(6):
        previous, last = last, factor * last - previous
        result.append(last)
    return np.array(result)


def report():
    traces = dict(answers())
    rows = []
    for level in s.SEEDS:
        for arm in s.ARMS:
            signal = traces[level, arm, 1] - traces[level, arm, -1]
            estimate = predict(*signal[:2])
            error = (
                None
                if estimate is None
                else float(np.max(abs((signal[2:] - estimate) / signal[0])))
            )
            rows.append(
                dict(
                    level=level,
                    arm=arm,
                    raw=signal.tolist(),
                    initial_over_sigma=abs(float(signal[0])) / sqrt(78 / 25),
                    forecast=None if estimate is None else estimate.tolist(),
                    error=error,
                    compatible=None if error is None else error < 1e-5,
                )
            )
    return rows


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
