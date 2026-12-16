"""Infer a joined charge record from a blind terminal marginal."""

import json
from pathlib import Path

import numpy as np

from ..rest_reference import reply_span as source
from ..rest_reference.spatial_gap import PIN

OUT = Path(__file__).with_suffix(".json")
VALUES = (-1, -0.75, -0.25, 0, 0.25, 0.75, 1)


def entropy(table):
    return -np.sum(table * np.log(table))


def decode(hop, later):
    change = 2 * (later - 1 / 3) / hop
    first = np.array([1 / 3 + change, 1 / 3 - change]) / 2
    both = np.array([hop**2, hop * (1 - hop)]) / 6
    miss = first - both
    return np.stack((both, 1 / 6 - both, miss, 1 / 3 - miss), axis=1).reshape(2, 2, 2)


def trial(sweep, rho):
    """Index by sender, launch hit/miss, then far hit/miss at two."""
    joint = np.zeros((2, 2, 2))
    masked = np.zeros_like(rho)
    for i in range(2):
        q = np.diag(np.eye(3)[i])
        for j, op in enumerate((q, np.eye(3) - q)):
            u = sweep @ op
            part = u @ rho @ u.conj().T / 2
            joint[i, j] = part[2, 2].real, part[:2, :2].trace().real
            masked += part
    blind = source.YES @ masked @ source.YES + source.NO @ masked @ source.NO
    full = np.diag(np.diag(masked))
    return joint, blind, full


def two_copy(p, rows):
    """Two independent launches. Predict the coincidence slope from 4 alone."""
    u, v = (2 - p) / 12, (2 + p) / 12
    origin = p * (1 - 2 * p) / 12
    speed = (rows[0]["terminal"] - rows[-1]["terminal"]) / (2 * p)

    def angle(x):
        return np.arctanh(x / u) + np.arctanh(x / v)

    gain = angle(origin) / (4 * origin)
    checks = []
    for row in rows:
        x = origin + (row["terminal"] - 1 / 3) / p
        checks.append(
            dict(
                t=row["t"],
                same_word=np.square(row["joint"]).sum(),
                entropy_slope=2 * speed * angle(x),
                coincidence_slope=-8 * speed * x,
                residual=2 * speed * (angle(x) - 4 * gain * x),
            )
        )
    return dict(blank_gain=gain, speed=speed, checks=checks)


def panel(field):
    sites, (a, b) = source.guide(field)
    sweep = b @ a
    plus, minus = source.launches(sweep)
    hop = abs(a[1, 0]) ** 2
    rows = []
    for t in VALUES:
        rho = ((1 + t) * plus + (1 - t) * minus) / 2
        joint, blind, full = trial(sweep, rho)
        later = source.history(sweep, blind, (1,))[0]
        rows.append(
            dict(
                t=t,
                terminal=later,
                resolved=source.history(sweep, full, (1,))[0],
                joint=joint.tolist(),
                inferred_entropy=entropy(decode(hop, later)),
                observed_entropy=entropy(joint),
                hidden_sender_entropy=entropy(joint.sum(axis=0)),
            )
        )
    return dict(
        field=field, sites=sites, hop=hop, rows=rows, collision=two_copy(hop, rows)
    )


def report():
    return dict(manifest=PIN, panels=[panel(f) for f in (-1, 0)])


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
