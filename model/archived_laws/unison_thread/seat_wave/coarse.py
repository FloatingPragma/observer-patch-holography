"""Descriptive split of first-transfer and retention information on the same records."""

import json
import numpy as np

from . import stay as s
from .launch_check import integrate as directions


def detail(m):
    move = directions(m)
    stay = s.integrate(m, 0.5)[:, :3]
    joint = np.column_stack((stay, move[:, :3] - stay, move[:, 3]))
    if np.any(joint <= 0):
        raise ValueError("support")
    return joint


def describe(rows, y, stay, signed):
    a, b = map(detail, signed)
    joint = np.where(stay != 3, stay, y + 3)
    result = {}
    for name, address, target in (
        ("first", [0, 1, 2, 0, 1, 2, 3], y),
        ("held", [0, 1, 2, 3, 3, 3, 3], stay),
        ("both", list(range(7)), joint),
    ):
        mapping = np.eye(max(address) + 1)[address]
        p, q = a @ mapping, b @ mapping
        r = np.log(p / q)
        ll = r[np.arange(len(y)), target]
        result[name] = dict(
            expected=float(np.sum(p * r)),
            log_ratio=float(ll.sum()),
            double=float(ll[rows[:, 2] == 1].sum()),
            vacancy=float(ll[rows[:, 2] == -1].sum()),
        )
    return result


def report():
    with np.load(s.PACKET, allow_pickle=False) as data:
        return {
            key: describe(
                *(data[key + "_" + col] for col in ("rows", "y", "stay", "signed"))
            )
            for key in [*s.s.LAUNCH, *s.s.LARGER, *s.s.STAY]
        }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
