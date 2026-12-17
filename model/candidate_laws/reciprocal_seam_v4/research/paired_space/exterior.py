"""Archived home reports at all receivers sharing the six-holder component."""

import hashlib
import json
from pathlib import Path

import numpy as np

from ..conformal_path.receiver import RELEASE, RUNS, SEED, digest
from .echo import PATH

HERE = Path(__file__).resolve().parent
ORIGINS = list(PATH) + [401, 494]


def archive():
    row = next(
        x
        for x in json.loads((RUNS / "manifest.json").read_bytes())["runs"]
        if x["level"] == 4 and x["seed"] == SEED
    )
    path = RUNS / row["archive"]
    source = json.loads((HERE / "pulses.json").read_bytes())["source"]
    assert source["release"] == RELEASE
    assert digest(path) == source["archive_sha256"] == row["archive_sha256"]
    with np.load(path, allow_pickle=False) as a:
        assert int(a["seed"]) == SEED and int(a["level"]) == 4
        tags = a["first_receipts"]
        peers = a["neighbors"]
        reverse = a["reverse"]
        base = a["primary_rows"]
    assert hashlib.sha256(base.tobytes()).hexdigest() == row["primary_rows_sha256"]
    offers = base[:, 7, None] >> np.arange(3) & 1
    active = offers & offers[peers, reverse]
    return tags, peers, active, base[:, 0], source


def verify(tags, peers, active, home):
    # Verify each received original report through its actual supplier
    # and that supplier's own earlier first receipt, down to the home.
    count = 0
    for origin in ORIGINS:
        w = tags[:, origin]
        assert w[origin] == (int(home[origin]) << 2) + 3
        others = np.flatnonzero((w != 65535) & (np.arange(len(w)) != origin))
        slot = w[others] & 3
        assert np.all(slot < 3) and np.all(active[others, slot])
        supplier = peers[others, slot]
        assert np.all((w[others] >> 2 & 3) == home[origin])
        assert np.all((w[others] >> 4) == (w[supplier] >> 4) + 1)
        count += len(others)
    return count


def receipt():
    tags, peers, active, home, source = archive()
    checked = verify(tags, peers, active, home)
    receivers = np.flatnonzero(
        (tags[:, 483] != 65535) & ~np.isin(np.arange(len(tags)), PATH)
    )
    records = tags[np.ix_(receivers, PATH)]
    assert (records != 65535).all()
    versions = (records >> 4).astype(int)
    offsets, count = np.unique(versions - versions[:, 4:5], axis=0, return_counts=True)
    examples = {}
    for i in [403, 489, 482, 483, 0]:
        words = tags[i, ORIGINS]
        examples[str(i)] = {
            "last_productive": int((tags[i, tags[i] != 65535] >> 4).max()),
            "first": (words >> 4).tolist(),
            "packed": words.tolist(),
            "via": [int(peers[i, k]) if k < 3 else None for k in words & 3],
        }

    def cross(i, j):
        a, b = examples["403"]["first"], examples["489"]["first"]
        return (a[i] - a[j]) - (b[i] - b[j])

    tripod = [483, 481, 480, 482]
    return {
        "source": source,
        "origins": ORIGINS,
        "reading": "Each archived home at version zero. First productive receipt including recorded supplier. Local versions only.",
        "seed": SEED,
        "level": 4,
        "receiver_count": len(receivers),
        "verified_nonlocal_tags": checked,
        "offsets_to_483": offsets.tolist(),
        "multiplicity": count.tolist(),
        "common_port": int(
            np.sum(np.all((records & 3) == (records[:, 4:5] & 3), axis=1))
        ),
        "same_word_481_480": int(np.sum(records[:, 3] == records[:, 5])),
        "examples": examples,
        "contrast_291_481": cross(1, 3),
        "contrast_401_494": cross(6, 7),
        "tripod": tripod,
        "tripod_first": (tags[np.ix_(tripod, tripod)] >> 4).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=1))
