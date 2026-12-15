"""Two independent terminal label changes and the fixed-mean-charge test."""

from pathlib import Path
import json

import numpy as np

from . import colour_edge

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9
PROBES = np.array([[1, 0], [0, 1], [1, 1], [1, 1j]], complex)
PROBES[2:] /= np.sqrt(2)


def measure(side):
    """No tag condition. Read each local label on the same four preparations."""
    g, x, _ = colour_edge.launch(side)
    words = g.data[0]
    prob = (abs(x @ PROBES.T) ** 2).sum(axis=1)
    return np.stack(
        [[prob[words[:, end] == j].sum(axis=0) for j in (5, 1)] for end in (0, 9)]
    )


def decode(readings):
    """Axes Z,X,Y on the two lines. Rows are independent endpoint experiments."""
    first, second, plus, plus_i = readings.transpose(2, 0, 1)
    mean = (first + second) / 2
    return mean, np.stack([first - mean, plus - mean, plus_i - mean], axis=2)


def slope(rates, r):
    """Gradient in the lower and combined-colour probabilities."""
    neutral = (1 - rates.sum(axis=1, keepdims=True)) / (1 + r)
    return np.log(neutral * [1, 3] / rates) + r * np.log(r) / (1 + r)


def charge_path(change):
    gradients = np.array([-3, 1]) @ change
    axis = np.cross(*gradients)
    return axis / np.linalg.norm(axis)


def receipt():
    return {
        "unit": UNIT,
        "ends": [0, 9],
        "labels": ["lower", "any colour"],
        "columns": ["first", "second", "equal real", "equal +i"],
        "readings": {
            side: np.rint(UNIT * measure(side)).astype(int).tolist() for side in "NP"
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
