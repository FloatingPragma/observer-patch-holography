"""Direct replays of the two-listener ambiguities on a fresh Hinge preparation."""

import json
from pathlib import Path

import numpy as np

from ..screen import Screen
from .field import unfold
from .front import prepare
from .rings import SITES
from .survey_panel import links, measured, samples


def first_difference(x, y):
    idx = np.flatnonzero((x != y).any(axis=1))
    return int(idx[0]) + 1 if len(idx) else None


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    aliases = json.loads(Path(__file__).with_name("blind_ranges.json").read_text())[
        "collisions"
    ]["19"]
    s = Screen(5)
    patch = unfold(s, SITES[0], 42)
    setup, _, frame, digest = prepare(s, patch, 14130217)
    tree = links(s, SITES)
    records = {}
    for pair, v in aliases.items():
        chosen = [
            tuple(h for h, k in zip(SITES, v, strict=True) if k == sign)
            for sign in (-1, 1)
        ]
        a, b = [measured(s, setup, sites, tree, digest, stop=30)[0] for sites in chosen]
        result = []
        for h in map(int, pair.split("-")):
            x, y = a[:, h], b[:, h]
            assert np.array_equal(samples(x), samples(y))
            edited = x.copy()
            edited[-1, 0] += 1
            assert not np.array_equal(samples(edited), samples(y))
            lane = first_difference(x[1::2], y[1::2])
            odd = first_difference(x[::2], y[::2])
            result.append(
                dict(
                    even_lane=2 * lane if lane else None,
                    odd_lane=2 * odd - 1 if odd else None,
                    full_even_sum=bool(
                        np.array_equal(x[1::2].sum(axis=1), y[1::2].sum(axis=1))
                    ),
                )
            )
        records[pair] = result
    return dict(frame=frame, records=records, replay=digest.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
