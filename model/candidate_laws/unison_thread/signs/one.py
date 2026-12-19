"""Receiver 0 alone, using its original measurements, with no paired subtraction."""

from math import erfc, sqrt
import json
import numpy as np

from . import read, select, follow
from ..compass import archive

HERE = select.HERE


def forecast():
    s = follow.choice()
    info, tape = archive.inputs(s["key"])
    opening = tape["lo"][0] - tape["hi"][0]
    h = s["horizon"]
    direct = read.predict(info, tape["lab"], opening, h)
    opening[s["even"]] *= -1
    control = read.predict(info, tape["lab"], opening, h)
    _, corners = select.compare(info, tape["lab"])
    keep = np.ones(direct.shape[1], dtype=bool)
    keep[corners[s["even"]]] = False
    return (direct - control)[:, keep], ((direct + control) / 2)[:, keep], keep


def report():
    d, midpoint, keep = forecast()
    norm = np.linalg.norm(d)
    source = HERE / "long/answers.npz"
    if (
        select.digest(source)
        != json.loads((HERE / "long/receipts.json").read_bytes())["hashes"][
            "answers.npz"
        ]
    ):
        raise ValueError("changed receipt")
    with np.load(source) as f:
        y = f["base"][:, keep]
    z = float(np.sum(d * (y - midpoint)) / (sqrt(3) * norm))
    mean = float(norm / (2 * sqrt(3)))
    return dict(
        plan=select.digest(HERE / "ONE_PLAN.md"),
        source=select.digest(source),
        shape=d.shape,
        direct=mean,
        control=-mean,
        z=z,
        tail=erfc((z + mean) / sqrt(2)) / 2,
        residual=z - mean,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
