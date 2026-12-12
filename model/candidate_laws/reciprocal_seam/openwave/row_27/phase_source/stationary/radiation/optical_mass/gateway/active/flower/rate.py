"""What a fixed probability per source record means for the release."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def envelopes(record, p=1e-15):
    """Enclose the finite-probability contrast divided by p on the plane.

    Each direction of the free one-step band has speed at most 3h = 1.
    Even for arbitrary multi-hit dynamics a colour difference of two such
    velocities has magnitude at most two. No independent field resets.
    """
    n = record["lags"]
    assert 0 < p < 1 and n > 1
    result = {}
    for name, case in record["cases"].items():
        out = []
        for row in case["records"]:
            x = row["sum_through_end"]
            b = abs(x) * (n - 1) * p + n * (n - 1) * p * row["radius"] ** 2
            out.append((x - b, x + b))
        result[name] = np.array(out)
    return result


def check():
    record = json.loads((HERE / "readings.json").read_text())
    x = envelopes(record)
    assert (x["both"][:, 1] < x["double"][:, 0]).all()
    assert (x["double"][:, 1] < 0).all()
    print("352-lag ranges of scaled motion including worst-case repeated hits")
    for name, values in x.items():
        print(name, values[:, 0].min(), values[:, 1].max())
    print("Minimum equal-work separation", min(x["double"][:, 0] - x["both"][:, 1]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
