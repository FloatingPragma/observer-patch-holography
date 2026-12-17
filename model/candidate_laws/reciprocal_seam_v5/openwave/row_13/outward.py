"""Two terminal charge orders at the outward contact of the v5 World ten."""

import json
from hashlib import sha256
from math import hypot, pi, sin

import numpy as np

from . import colour_guard as c

UNIT = c.profile.UNIT
POSITIVES = (0, 1, 4, 5, 7, 8)


def transfer(delta):
    r = hypot(pi / 4, delta / 216)
    return (pi * sin(r) / (4 * r)) ** 2


def schedule():
    links, _, _ = c.guide.registration()
    edges = sorted(range(9), key=lambda j: links[j, j + 1])
    panel = c.guide.v5.Sector(
        [(k, k + 1) for k in edges], dict.fromkeys(range(10), 1), [0] * 9
    )
    layers = tuple(tuple(edges[i] for i in group) for group in panel.layers)
    assert layers == ((6, 2), (7, 1, 5), (4, 8, 0), (3,))
    return layers


def orders(words, companion):
    inside = ((words == 1) == np.isin(np.arange(10), POSITIVES)).all(axis=1)
    inside &= words[:, 9] == companion
    flipped = words[:, [*range(8), 9, 8]]
    outside = ((flipped == 1) == np.isin(np.arange(10), POSITIVES)).all(axis=1)
    outside &= flipped[:, 9] == companion
    assert inside.sum() == outside.sum() == 3
    return inside, outside


def rates(columns, masks, frame, repeated):
    """One column per branch of the optional unread copy. Sum over branches."""
    y = columns.reshape(-1, 5, columns.shape[1])
    values = []
    for mask in masks:
        colour = y[mask].transpose(0, 2, 1) @ frame.T
        values.extend(
            [np.linalg.norm(colour) ** 2, np.linalg.norm(colour[..., repeated]) ** 2]
        )
    return c.profile.record(values)


def report():
    ref = json.loads((c.profile.HERE / "profile.json").read_bytes())
    assert ref["manifest"] == c.guide.stream.PIN
    assert sha256(c.profile.ARCHIVE.read_bytes()).hexdigest() == ref["guide_sha256"]
    layers = schedule()
    guide = c.profile.source.guide(False)
    frame = c.embedding(guide)
    _, repeated = c.certificate()
    words, _, _, cuts = guide.data
    flag = np.repeat(cuts[:, 8] == -1, 5)
    assert np.array_equal(cuts[:, 8] == -1, words[:, 9] == 1)
    result = {
        "manifest": ref["manifest"],
        "guide_sha256": ref["guide_sha256"],
        "homes": c.guide.PATH,
        "layers": layers,
        "unit": UNIT,
        "columns": ["inside", "tagged_inside", "outside", "tagged_outside"],
    }
    for arm, held in (("N", 4), ("P", 5)):
        phase = ref[arm]["duration_and_phase"][1]
        x, _ = c.profile.line(
            guide, {"unit": ref["unit"], arm: {"phase": phase}}, arm, held
        )
        masks = orders(words, held)
        delta = 1 - c.guide.v5.Q[held] ** 2
        rows = {"companion": held, "delta": delta, "hop": round(transfer(delta) * UNIT)}
        x = x[:, None]
        for stop in range(1, 8):
            layer = layers[(stop - 1) % 4]
            if stop == 3:
                parked = guide.layer((4, 0)) @ x
                rows["parked_3"] = rates(parked, masks, frame, repeated)
            x = guide.layer(layer) @ x
            if stop in (2, 3, 6, 7):
                rows[str(stop)] = rates(x[:, :1], masks, frame, repeated)
            if stop == 3:
                x = np.column_stack([x[:, 0], x[:, 0] * flag, x[:, 0] * ~flag])
            if stop in (6, 7):
                rows[f"copied_{stop}"] = rates(x[:, 1:], masks, frame, repeated)
                assert np.linalg.norm(x[:, 0] - x[:, 1:].sum(1)) < 1e-11
        result[arm] = rows
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
