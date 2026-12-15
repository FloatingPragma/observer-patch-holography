"""Predict records at 291 and 288 from the unprobed central equality at release."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ..row_26 import three_balance as stock

OUT = Path(__file__).with_suffix(".json")


def columns(table):
    x = np.zeros((3,) * 6 + (table.cols,), int)
    for row, word in enumerate(stock.pair.WORDS):
        x[tuple(i - 1 for i in word)] = np.asarray(table.row(row), int).ravel()
    return x


def raw(table, denominator, sender=3, receivers=(1, 0), visits="ABABAB"):
    # Replace the sender by tag 0. The unused column indices store its discarded
    # colour and the preparation index. They are traced, never conditioned on.
    x = columns(table)
    y = np.zeros((3,) * 7 + (table.cols,), complex)
    np.moveaxis(y, sender, 0)[0] = np.moveaxis(x, sender, -2)
    out = []
    for visit in visits:
        for j in (1, 3) if visit == "A" else (0, 2, 4):
            y = y + 1j * y.swapaxes(j, j + 1)
            denominator *= 2
        assert np.vdot(y, y).real == denominator
        seen = []
        for i in receivers:
            s = np.moveaxis(y, i, 0)[0]
            hit = F(int(np.vdot(s, s).real), denominator)
            seen.append((3 * hit - 1) / 2)
        out.append(seen)
    return np.array(out, dtype=object)


def experiment():
    uniform, ray, marked = map(lambda pair: raw(*pair), stock.ensembles())
    return ray, 5 * (uniform - ray), (5 * uniform + 12 * marked) / 17


def inward(keys):
    """Launch just before the first contact toward each receiver."""
    uniform, ray, _ = stock.ensembles()
    runs = {}
    for key in keys:
        sender, receiver = map(int, key)
        n = abs(receiver - sender)
        origin = (sender - int(sender > receiver)) % 2
        visits = "BABABA"[origin : origin + n]
        u, z = (
            raw(*case, sender, (receiver,), visits)[:, 0] for case in (uniform, ray)
        )
        runs[key] = dict(
            visits=visits,
            intercept=list(map(str, z)),
            slope_per_p=list(map(str, 5 * (u - z))),
        )
    return runs


def mirrors():
    return inward([f"{i}{5 - i}" for i in range(6)])


def receipt():
    data = json.loads(stock.OUT.read_bytes())
    ray, slopes, control = experiment()

    def encode(rows):
        return [list(map(str, row)) for row in rows]

    return {
        "chart": data["chart"],
        "sender": 481,
        "receivers": [291, 288],
        "writes": "ABABAB",
        "quantity": "3/2 times (tag pass minus 1/3)",
        "intercept": encode(ray),
        "slope_per_p": encode(slopes),
        "by_p": {
            str(p): encode(ray + slopes * p)
            for p in [
                F(data["balanced"]["equal"][2]),
                F(1, 15),
                F(1, 13),
                F(data["nearby"]["equal"][2]),
            ]
        },
        "marked": encode(control),
        "first_inward_mirror_trials_by_site": mirrors(),
        "ordinary_B_start_by_site": inward(("03", "30", "01", "54", "04", "51")),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
