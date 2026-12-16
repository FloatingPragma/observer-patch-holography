"""Predict a held splitting from one-sweep local rate comparisons on all guides."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from . import spatial_gap as sg

OUT = Path(__file__).with_suffix(".json")
SIZES = (2, 4, 6)
EPS = 1e-8
ENTRY = 560 * EPS
MAX_NORM = np.sqrt(24) * ENTRY
# Only the one-sweep causal stencil, independent of field choice.
SUPPORT = tuple(tuple(range(i - i % 2, i - i % 2 + 4)) for i in range(6))


def observations(u):
    """Six groups of four sharp rates and twenty-three interference links."""
    t = u[1:7]
    sharp = [[float(abs(t[i, j]) ** 2) for j in cols] for i, cols in enumerate(SUPPORT)]

    def compare(a, b):
        return [float(abs(a + z * b) ** 2 / 2) for z in (1, 1j)]

    within = [
        [compare(t[i, a], t[i, b]) for a, b in pairwise(cols)]
        for i, cols in enumerate(SUPPORT)
    ]
    between = [
        compare(t[i, j], t[i + 1, j]) for i, j in enumerate(x[0] for x in SUPPORT[1:])
    ]
    return dict(sharp=sharp, within=within, between=between)


def reconstruct(record):
    t = np.zeros((6, 8), complex)
    sharp = np.asarray(record["sharp"])
    if sharp.min() <= 0.49**2 + EPS:
        raise ValueError("weak anchor")

    def cross(a, b, counts):
        x, y = counts
        baseline = (a + b) / 2
        p = (x - baseline) + 1j * (baseline - y)
        if abs(abs(p) - np.sqrt(a * b)) > 6 * EPS:
            raise ValueError("incompatible coherent amplitudes")
        return p / abs(p)

    base = 1.0
    for i, cols in enumerate(SUPPORT):
        if i:
            j = cols[0]
            prev = t[i - 1, j]
            base = (
                prev
                / abs(prev)
                * cross(
                    sharp[i - 1, SUPPORT[i - 1].index(j)],
                    sharp[i, 0],
                    record["between"][i - 1],
                )
            )
        t[i, cols[0]] = base * np.sqrt(sharp[i, 0])
        for k, (a, b) in enumerate(pairwise(cols)):
            base *= cross(sharp[i, k], sharp[i, k + 1], record["within"][i][k])
            t[i, b] = base * np.sqrt(sharp[i, k + 1])
    return t


def repeat(n, k=0.0):
    block = (np.arange(8) - 1) // n
    return ((-1.0) ** (block * (n // 2)) * np.exp(1j * k * block))[:, None] * np.eye(n)[
        (np.arange(8) - 1) % n
    ]


def gap(u):
    angles = np.sort(np.angle(np.linalg.eigvals(u)))
    return float(np.min(np.diff(np.r_[angles, angles[0] + 2 * np.pi])))


def read(t):
    choices = []
    for n in SIZES:
        r = repeat(n)
        out = t @ r
        m = out[:n]
        # Necessary if one repeating cell gives a norm-preserving readout.
        discrepancy = float(np.linalg.norm(out - r[1:7] @ m, 2))
        left, s, right = np.linalg.svd(m)
        singular = float(np.max(abs(s - 1)))
        rho = float(np.sqrt(8 // n + int(8 % n != 0)) * MAX_NORM)
        tol = (1 + np.sqrt(6 // n + int(6 % n != 0))) * rho
        choices.append(
            dict(n=n, repeat_error=discrepancy, unit_error=singular, limit=float(tol))
        )
        if discrepancy <= tol and singular <= rho:
            return dict(
                period=n,
                choices=choices,
                forecast=gap(left @ right),
                angle_tolerance=float(4 * np.arcsin(rho)),
            )
    raise ValueError("no admissible cell")


def report():
    data = json.loads(sg.INPUT.read_bytes())
    panels = {}
    checks = []
    for src in data["sources"]:
        for arm in src["settings"]:
            u = sg.step(*sg.guide(src, arm))
            record = observations(u)
            # No field, beat, branch selector or menu label enters this inversion.
            t = reconstruct(record)
            choice = read(t)
            key = f"{arm['pattern']}_{arm['f']}"
            if key not in panels:
                panels[key] = dict(raw=record, **choice)
            else:
                for label, values in record.items():
                    np.testing.assert_allclose(
                        values, panels[key]["raw"][label], atol=1e-12, rtol=0
                    )
            a, b, c, d = arm["ports"]
            held = abs(float(np.arctan2(c - d, a - b)))
            delta = abs(held - choice["forecast"])
            checks.append(
                dict(
                    group=src["group"],
                    entry=src["entry"],
                    key=key,
                    n=choice["period"],
                    held=held,
                    error=delta,
                    match=delta <= choice["angle_tolerance"] + arm["beat_error"],
                )
            )
    return dict(
        manifest=data["manifest"],
        packet=data["packet_sha256"],
        panels=panels,
        tests=checks,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
