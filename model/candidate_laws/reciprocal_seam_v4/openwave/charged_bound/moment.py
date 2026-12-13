"""An exact eight-outcome contrast excluding additive electric corrections."""

import argparse
import json
from math import cos, hypot, sin
from pathlib import Path

import numpy as np

from . import parity as m


def differences():
    # Operators in order Q=R+L, J=R-L and 2M. Input basis is the
    # sorted positive assignment in each of eight charge configurations.
    def pattern(i):
        x = (0, 0, 0, 1, 5, 2, 3, 0, 0, 0)
        for k in range(3):
            if i & (1 << k):
                x = m.swap(x, 2 + 2 * k)
        return x

    def charge(x):
        return tuple(m.Q[t] for t in x)

    index = {charge(pattern(i)): i for i in range(8)}
    out = np.zeros((3, 8, 8), complex)
    for i in range(8):
        for a in range(8):
            b = a + 1
            right = 1 if a % 2 else -1
            weight = np.array([1, right, 2 * a - 7])
            for c, seq in (
                (-1, (a,)),
                (-1, (b,)),
                (-1, (a, b, a)),
                (1j * right, (a, b)),
                (-1j * right, (b, a)),
            ):
                y = pattern(i)
                for edge in reversed(seq):
                    y = m.swap(y, edge)
                k = index.get(charge(y))
                if k is None:
                    continue
                names = [v for v in y if 0 < v < 5]
                # An odd permutation contributes 1-(-1), an even one 0.
                if names in ([2, 1, 3], [1, 3, 2], [3, 2, 1]):
                    out[:, k, i] += 2 * c * weight
    return out


def defect(z):
    u, v = z["start"], z["after"]
    q0 = u["right"] + u["left"]
    q1 = v["right"] + v["left"]
    j = u["right"] - u["left"]
    return np.array(
        [q1 - q0, v["right"] - v["left"] - j, q1 * v["center"] - q0 * u["center"] - j]
    )


def run():
    receipt = m.run()
    m.b.check(receipt, json.loads(Path(m.__file__).with_suffix(".json").read_bytes()))
    w = hypot(m.G, 1 / 216)
    p = (m.G * sin(w) / w) ** 2
    y = m.G * sin(w) * cos(w) / w
    predicted = np.array([4 * (p - y), 2 - 4 * p, 2 * p - 1])
    a, b = receipt["shell"]
    rows = []
    for r in range(4):
        first, second = defect(a[r]), defect(b[r])
        rows.append(
            dict(
                symmetric=first.tolist(),
                alternating=second.tolist(),
                contrast=(first - second).tolist(),
            )
        )
    np.testing.assert_allclose(rows[1]["contrast"], predicted, atol=3e-13, rtol=0)
    np.testing.assert_allclose(
        rows[2]["contrast"], predicted * [1, -1, -1], atol=3e-13, rtol=0
    )
    return dict(
        source=receipt["source"],
        guide_sha256=receipt["guide_sha256"],
        manifest_sha256=receipt["manifest_sha256"],
        move=p,
        quadrature=y,
        components=["total", "imbalance", "moment"],
        lower_ranks=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    path = Path(__file__).with_suffix(".json")
    result = run()
    if options.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    m.b.check(result, json.loads(path.read_bytes()))
    print("Verified", path.name)
