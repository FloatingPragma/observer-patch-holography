"""Three charge-preserving corrected words on chart 30, in both orders."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..acquire import booked, opening, routes

WORDS = ((27, 58), (37, 48), (75, 106))
HERE = Path(__file__).resolve().parent


def acquire(folder):
    manifest, files, keys, loads, u, v, s, t, a, q, _ = booked(folder, np.ravel(WORDS))
    assert np.all(a[:, 0] == 30)
    c = np.zeros((2, 3, 24, 2), dtype=int)
    for i, trials in enumerate(WORDS):
        for j, b in enumerate((0, 2)):
            z = a[(loads[v] == b) & np.isin(a[:, 1], trials)]
            c[j, i, :, 0] = np.bincount(z[:, 2], minlength=24)
            c[j, i, :, 1] = np.bincount(z[:, 2], weights=z[:, 4], minlength=24)
    assert c[..., 0].sum() == len(a)
    # Illustrate the first axis with a colour reading on the separate idle arm.
    ids = np.flatnonzero(np.isin(a[:, 1], WORDS[0]) & (q == 1))
    k = ids[np.argmin(abs(keys[u[ids]].astype(int) - routes.HOME))]
    return dict(
        release=manifest["release"],
        manifest_sha256=opening.MANIFEST,
        files=files,
        words=WORDS,
        example=dict(
            source=int(keys[u[k]]),
            receiver=int(keys[v[k]]),
            receiver_load=int(loads[v[k]]),
            terminal=a[k].tolist(),
            left=s[k].tolist(),
            right=t[k].tolist(),
        ),
        counts=c.tolist(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    print(json.dumps(acquire(p.parse_args().folder), separators=(",", ":")))
