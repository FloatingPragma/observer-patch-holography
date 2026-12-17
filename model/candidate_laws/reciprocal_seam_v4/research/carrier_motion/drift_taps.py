"""Unlabelled optical follow-up on the four recorded stops of a strict birth.

Each recorded upper and lower drives its local planar aperture on a
separate replica. Only the product is retained. No centre, depth, pair
metric or inter-mark optical lag is supplied to this instrument.
"""

import json

import numpy as np

from .registration import HERE, digest

FILE = HERE / "drift_taps.npz"
STOPS = (74, 25, 98, 31)
TIMES = (4, 5, 8, 15, 32)
EARLY = 1.875
DIGITS = 10**14
PATHS = HERE / "birth_paths_signs.json"
PILOTS = HERE / "free_pair.json"
RATES = np.array([1.08, 0.92, 1.14, 1.06, 1.02, 0.96])
SHIFTS = np.array([0.125, -0.13, 0.085, -0.08, 0.035, -0.15])
HOMES = (0, 1, 2, 4, 3, 2)


def preparation():
    assert (
        digest(PATHS)
        == "2c9971de36b5ca5fb60421708e650a7a0666ad3eb53aae225a8b155d3176a949"
    )
    assert (
        digest(PILOTS)
        == "b16b40e62a2afa8a4662af352dbaa9e41eef9545bdfe04d38ad07f3bcf1c4d4e"
    )
    path = json.loads(PATHS.read_bytes())
    pilot = json.loads(PILOTS.read_bytes())
    for k in ("manifest_sha256", "guide", "run", "release"):
        assert pilot[k] == path[k]
    # Single arm registration from signed reports of individual contacts.
    xy = np.vstack([np.zeros(12), np.cumsum(pilot["signed_pilots"], axis=0) / 2])
    panel = path["panels"][0]
    letters = panel["alphabet"]
    readings = np.array(
        [[letters[dict(row["links"])[t]] for t in STOPS] for row in panel["reports"]]
    )
    arms = np.stack([np.argmax(readings == tag, axis=-1) for tag in (4, 5)], axis=-1)
    assert np.all(arms[..., 0] != arms[..., 1])
    return xy, arms


def tape():
    xy, arms = preparation()
    rng = np.random.default_rng(202612160731)
    # Anonymous row serials for matched events. Never expose a gain,
    # launch time, position or the number of copies to either group.
    order = rng.permutation(len(arms))
    arms = arms[order]
    start = rng.uniform(-0.30, 0.30, arms.shape[:2])
    data = {}
    for j, site in enumerate(HOMES):
        scale = RATES[j]
        lag = SHIFTS[j] + scale * start
        leg = (scale**2) * np.square(xy[arms] - xy[site]).sum(axis=-1)
        if j % 3:
            # Only the last stops are broadcast to the two assistants.
            lag, leg = lag[:, -1], leg[:, -1]
        gain = rng.uniform(24, 48, lag.shape)
        shifted = np.array(TIMES) - lag[..., None]
        blocks = shifted[..., None] ** 2 - leg[..., None, :]
        assert blocks.min() > 0 and shifted.min() > 0
        data[f"t{j}"] = np.rint(
            DIGITS * gain[..., None] / np.sqrt(blocks).prod(axis=-1)
        ).astype(np.int64)
        if j % 3 == 0:
            data[f"earlier{j}"] = np.all(
                (EARLY - lag[..., None]) > np.sqrt(leg), axis=-1
            )
    return data, order, start


if __name__ == "__main__":
    np.savez_compressed(FILE, **tape()[0])
