"""Resolve stationary active-price differences with no coherent sweep bypass."""

import json
from pathlib import Path

import numpy as np

from . import charged_edge as edge

OUT = Path(__file__).with_suffix(".json")
# Each fixed window is chosen from the calibrated spectrum, not a fitted peak.
ROWS = (
    (37, 65, 0, 2.48918794),
    (38, 65, 1, 2.48832473),
    (37, 38, 0, 0.00086321),
    (28, 33, 0, 0.16969410),
    (29, 33, 0, 0.14656859),
    (28, 29, 1, 0.02312550),
    (33, 39, 0, 0.47374344),
)


def scores(source):
    """Sum the two alternatives for the initial recorded price at either visit."""
    eye = np.eye(len(source.words))
    electric = (np.array(source.fluxes) ** 2).sum(axis=1) / 108
    return np.array(
        [
            np.diag(electric)
            + np.pi / 2 * sum((eye - eye[source.swaps[k]]) / 2 for k in layer)
            for layer in source.layers
        ]
    )


def waiting(w, u, price):
    """Randomize the number of unprobed sweeps before the sign pulse."""
    gap = w[None, :] - w[:, None]
    return u @ ((u.conj().T @ price @ u) * edge.window(gap)) @ u.conj().T


def taps(w, u, weighted, x, centre, gain=1.0):
    """Same terminal question for both origins, two doses and both masks."""
    gap = w[None, :] - w[:, None]
    obs = u.conj().T @ (x[:, None] * u)
    read = edge.window(gap - centre) * obs.T / len(x)
    sharp = [np.sum(obs * read * np.exp(1j * gap * m)) for m in (0, edge.DELAY)]
    dx = x[:, None] - x
    driven = []
    for dose in (9, 18):
        kicked = -1j * np.sin(dx * (gain * 6 * dose / 108)) * weighted
        driven.append(
            [
                np.sum((u.conj().T @ (kicked * mask) @ u) * read, axis=(1, 2))
                for mask in (1, abs(dx) == 2)
            ]
        )
    return dict(
        sharp=edge.encode(np.array(sharp)), driven=edge.encode(np.array(driven))
    )


def infer(record, centre):
    c, later = edge.decode(record["sharp"])
    raw, two = edge.decode(record["driven"]).transpose(1, 0, 2)
    single = raw - two
    ratio = np.linalg.norm(single[1]) / (2 * np.linalg.norm(single[0]))
    y = 1j * (single[0] / np.sin(0.5) + 2 * two[0] / np.sin(1)) / c
    return dict(
        frequency=float(
            centre
            + np.angle(later / c * np.exp(-1j * centre * edge.DELAY)) / edge.DELAY
        ),
        chi=float(np.arccos(ratio) / 54),
        action=y.real.tolist(),
        sweep=float(y.real.sum()),
    )


def report():
    source, f, _, x, _ = edge.apparatus()
    w, u = edge.spectrum(f)
    weighted = waiting(w, u, scores(source))
    lines = []
    for i, j, port, centre in ROWS:
        record = taps(w, u, weighted, x[port], centre)
        lines.append(
            dict(
                levels=[i, j],
                loop=edge.PROFILES[port][0],
                centre=centre,
                records=record,
                inferred=infer(record, centre),
            )
        )
    checks = []
    for a, b, c in ((0, 1, 2), (3, 4, 5)):
        y, z = [np.array(lines[k]["inferred"]["action"]) for k in (a, b)]
        _, _, port, centre = ROWS[c]
        bad = taps(w, u, weighted, x[port], centre, gain=1.25)
        checks.append(
            dict(
                held=c,
                forecast=(y - z).tolist(),
                determinant=float(np.linalg.det([y, z])),
                wrong_drive=infer(bad, centre),
            )
        )
    return dict(
        scope="Calculated two-lower active prices, radians per visit. Frequencies in radians per sweep.",
        manifest_sha256=edge.p.c.waves.step.PIN,
        holders=edge.p.PATH,
        pre_and_post_delay=[edge.M, edge.REPEATS],
        lines=lines,
        comparisons=checks,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
