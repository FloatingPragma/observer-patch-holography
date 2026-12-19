"""A simultaneous lower bound on mismatch for every constant-step wave prediction."""

import json

import numpy as np

from . import wave

# For a given source direction the whole gain family lies in a plane.
RADIUS = np.sqrt(2 * np.log(17 * len(wave.BANK) / 0.01))


def mismatch(row):
    def survives(z):
        poly = []
        for direction in row["contrasts"]:
            a, b = direction["mean"]
            v = np.array(direction["variance"])
            poly.append(
                dict(poly=(np.array([a * a, 2 * a * b, b * b]) - z * z * v).tolist())
            )
        return bool(wave.accepted(poly))

    lo = RADIUS
    if survives(lo):
        return dict(contrast_floor=0.0, distance=0.0, cost=0.0)
    hi = 2 * lo
    while not survives(hi):
        hi *= 2
    for _ in range(28):
        mid = (lo + hi) / 2
        if survives(mid):
            hi = mid
        else:
            lo = mid
    # Report a conservative grid value below the last excluded threshold.
    level = np.floor(lo * 1000) / 1000
    if level <= RADIUS:
        return dict(contrast_floor=0.0, distance=0.0, cost=0.0)
    if survives(level):
        raise ArithmeticError("not a uniform bound")
    D = np.sqrt(3) * (level - RADIUS)
    return dict(contrast_floor=level, distance=D, cost=D**2 / 12)


def run():
    report = json.loads((wave.HERE / "wave.json").read_bytes())
    return dict(
        radius=RADIUS, cases={k: mismatch(v) for k, v in report["cases"].items()}
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
