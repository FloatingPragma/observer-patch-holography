"""Companion check added after seeing the price scan. No price enters the moments."""

import argparse
import json
import numpy as np
from .acquire import HERE, meter, native, UNIT


def acquire(mounted):
    f, pairs, _ = native.preparation(
        native.LDC.resolve(), native.MANIFEST if mounted else None
    )
    s = pairs[0]["seam"]
    states = []
    a = np.diag(np.sqrt(np.arange(1, 28)), 1)
    # Vacuum, occupation one and four coherent phases. Build the latter
    # by a recurrence independent of the price calculation.
    for beta in (None, 0, 1, 1j, -1, -1j):
        y = np.zeros(28, complex)
        if beta is None:
            y[1] = 1
        else:
            y[0] = 1
            for i in range(1, 28):
                y[i] = y[i - 1] * beta / np.sqrt(i)
            y /= np.linalg.norm(y)
        states.append(y)
    states = np.array(states).T
    powers = []
    for j in range(26):
        x = (a + a.T) * f.mode_kick(f.kick(s, 1))[j] * np.sqrt(9 / f.Om[j])
        readings = []
        for t in (0, 1, 2):
            wave = states * np.exp(-1j * np.arange(28) * t * f.phi[j])[:, None]
            q = np.linalg.norm(x @ wave, axis=0) ** 2
            readings.append(meter([q[1], q[0], q[2:].mean()]))
        powers.append(readings)
    return dict(first=native.sha(HERE / "prices.json"), unit=UNIT, powers=powers)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    p.add_argument("--archive-only", action="store_true")
    opt = p.parse_args()
    data = acquire(not opt.archive_only)
    dest = HERE / "moments.json"
    if opt.write:
        with dest.open("x") as file:
            json.dump(data, file, separators=(",", ":"))
            file.write("\n")
    old = json.loads(dest.read_bytes())
    np.testing.assert_allclose(data.pop("powers"), old.pop("powers"), rtol=0, atol=100)
    assert data == old
    print("Verified all three electric powers in each line on all preparations.")
