"""How far does a stopped target shift in a collision with a single probe?"""

from pathlib import Path
import json
import subprocess
from functools import lru_cache
from hashlib import sha256
from math import floor

import numpy as np

from . import step
from ...research.strings import study
from ...research.free_records.box import cli

N = step.N
PROBE = 46
TARGET = 100
WIDTH = 0.034
RAYS = np.arange(-40, 41) / 5
PANEL = ((0.4, 89), (0.7, 76), (1.0, 81))
PHASES = np.array([1, -1, 1j, -1j])


def reported_lower(value):
    """Round only the stored lower bound down after amplified norm differences."""
    return floor(value * 10**8) / 10**8


@lru_cache(maxsize=16)
def coordinates(order, n=N):
    if order == 1:
        return (np.arange(n, dtype=int),)
    if order == 2:
        y, x = np.tril_indices(n, -1)
        return x, y
    raise ValueError("Only three upper reports")


def indices(n=N):
    z = np.arange(n, dtype=int)
    p, q = coordinates(2, n)
    m = np.repeat(z, z * (z - 1) // 2)
    left = np.arange(len(m)) - m * (m - 1) * (m - 2) // 6
    return p[left], q[left], m


def flight(v, n, t, ldc=None):
    path = Path(__file__).with_suffix(".mjs")
    cmd = ["node", str(path), str(n), str(t)]
    if ldc:
        cmd.append(str(ldc))
    out = subprocess.run(
        cmd, check=True, input=v.astype(np.complex128).tobytes(), stdout=subprocess.PIPE
    )
    final = np.frombuffer(out.stdout, np.complex128)
    assert final.shape == v.shape and abs(np.linalg.norm(final) - 1) < 1e-11
    return final


def spin(order, center, position, width=WIDTH):
    # The two-coordinate form uses (u v)^k for each pair of vacancies.
    # Each column has unit relative norm per cell before the envelope.
    x, *ys = coordinates(order)
    labels = center + width * RAYS
    u, v, r, norm = (
        np.array(z)
        for z in zip(*(study.factors(order, t) for t in labels), strict=True)
    )
    p = (x % 2)[:, None]
    powers = (u[:, 0] * v[:, 0]) ** np.arange(-N // 2, N // 2 + 1)[:, None]
    states = powers[(x - position) // 2 + N // 2] * np.where(p, v[:, 0] * r, 1.0) / norm
    if order == 2:
        y = ys[0]
        g = y - x - 1
        spacing = (u[:, 1] * v[:, 1]) ** np.arange(N // 2)[:, None]
        states *= spacing[g // 2] * np.where((y % 2)[:, None], r, 1.0)
        states *= np.where((g % 2)[:, None], np.where(p, v[:, 1], u[:, 1]), 1.0)
    env = np.exp(-(RAYS**2) / 4)
    states *= env
    states /= np.linalg.norm(states.sum(1))
    return labels, states, np.array([study.phases(order, t)[2] for t in labels])


def phase(order, d):
    reply = np.ones_like(d, dtype=complex)
    for a in ((order + 1) / 2, (order - 1) / 2):
        if a:
            reply *= (1j * d + a) / (1j * d - a)
    return reply


def delay(order, d):
    return sum(2 * a / (d * d + a * a) for a in ((order + 1) / 2, (order - 1) / 2) if a)


def q(order, t):
    return order / (t * t + order * order / 4) + order / (
        (t - 1) ** 2 + order * order / 4
    )


def join(n):
    if n == 1:
        a, b = coordinates(2)
        return a, b, b, a, a, b
    a, b, c = indices()
    return a, c * (c - 1) // 2 + b, c, b * (b - 1) // 2 + a, (a + b) / 2, c


def average(x, w):
    return float(x @ (abs(w) ** 2))


def unit(v):
    return v / np.linalg.norm(v)


def separated():
    # Same three stocks, two independently launched stationary singles as target.
    left, right = coordinates(2)
    a, b = (spin(1, 0.5, center)[1].sum(1) for center in (84, 116))
    return unit(a[left] * b[right])


def collision(n, d, t, ldc=None, split=False):
    ss, probe, op = spin(1, 0.5 + d, PROBE)
    ts, target, ot = spin(n, 0.5, TARGET)
    pin, tin, pout, tout, X, Y = join(n)
    lone = probe.sum(1)
    rest = separated() if split else target.sum(1)
    launch = lone[pin] * rest[tin]
    mass = float(np.linalg.norm(launch) ** 2)
    joint = flight(unit(launch), n + 1, t, ldc)
    one = flight(lone, 1, t, ldc)
    body = flight(rest, n, t, ldc)
    u = np.mean(coordinates(n), axis=0)
    site = np.arange(N)

    # The two recorded positions in a three-report trial are the rightmost
    # and the centre of the other two. No location is vetoed.
    def address(v, x):
        return average(x, v) / (N - 1)

    ports = [address(body, u), address(one, site), address(joint, X), address(joint, Y)]
    dx = (ports[2] - ports[0]) * (N - 1)
    dy = (ports[3] - ports[1]) * (N - 1)
    a, b = coordinates(2)
    compact = b - a <= 4 if n == 2 else np.ones(N, bool)
    far = (Y - (b[tout] if n == 2 else X)) >= 10
    close = compact[tout]
    bank = [
        float(abs(w[mask]) @ abs(w[mask]))
        for w, mask in (
            (rest, compact),
            (body, compact),
            (joint, close),
            (joint, far & close),
        )
    ]
    rec = dict(
        target_size=n,
        split=split,
        d=d,
        sweeps=t,
        input_order_probability=mass,
        ports=ports,
        close=bank,
        shifts=[dx, dy],
        # This ratio amplifies platform differences in the subtracted means.
        # Preserve the original ports and displacements for further inference.
        inferred=round(float(-dy * q(1, 0.5 + d) / dx), 8),
    )
    # A coherent comparison of a complete guide with two matched controls.
    # In the second arm only the terms with the probe on the right can
    # interfere. All other terminal words contribute to the equal baseline.
    ref = body[tout] * one[pout]
    missed = 1.0 - float(np.vdot(ref, ref).real)
    rates = []
    for z in (1, -1, 1j, -1j):
        v = joint + z * ref
        rates.append((float(np.vdot(v, v).real) + missed) / 4)
    rec["reference_miss"] = missed
    rec["fringe"] = rates
    if split:
        return rec
    group = [-2 * delay(n, d) / q(n, 0.5), 2 * delay(n, d) / q(1, 0.5 + d)]
    # A direct finite-band prediction without a trajectory fit.
    spread = ss[None, :] - ts[:, None]

    def prediction(S):
        amp = (target * ot**t) @ (S @ (probe * op**t).T)
        expected = amp[tout, pout]
        weight = float(np.linalg.norm(expected) ** 2)
        expected = unit(expected)
        shifts = [
            average(X, expected) - average(u, body),
            average(Y, expected) - average(site, one),
        ]
        return dict(
            weight=weight,
            error=float(np.linalg.norm(expected - joint)),
            shifts=shifts,
            mismatch=float(1 - abs(np.vdot(expected, joint)) ** 2),
        )

    rec["narrow"] = group
    rec["scattered"] = prediction(phase(n, spread))
    rec["uncorrected"] = prediction(np.ones_like(spread))
    return rec


def clock(n, ldc=None):
    # Same path and matching length. The window contains all predecessors
    # of the central word after one aligned sweep.
    xs = coordinates(n)
    lo = 98
    pick = (xs[0] >= lo) & (xs[-1] < lo + n + 4)
    at = np.flatnonzero(
        np.logical_and.reduce([x == lo + 2 + j for j, x in enumerate(xs)])
    ).item()
    mode = np.zeros(len(pick), complex)
    for i in np.flatnonzero(pick):
        mode[i] = study.amplitude(tuple(int(x[i]) - lo for x in xs), 0.5)
    v = unit(mode)
    ref = unit(pick.astype(complex))
    sizes = []
    rows = []
    for z in PHASES:
        raw = ref + z * v
        sizes.append(float(np.linalg.norm(raw) ** 2))
        src = unit(raw)
        end = flight(src, n, 1, ldc)
        rows.append([float(abs(w[at]) ** 2) for w in (src, end)])
    p, q0 = (PHASES.conj() * sizes) @ np.array(rows) / 4
    assert abs(abs(q0 / p) - 1) < 1e-12
    return dict(
        indices=[int(x[at]) for x in xs],
        norms=sizes,
        ports=rows,
        contrast=float(abs(p)),
        angle=float(-np.angle(q0 / p)),
    )


def read(mounted=False, ldc=None):
    wire = step.wire(mounted)
    raw = Path(step.__file__).with_suffix(".json").read_bytes()
    chart = json.loads(raw)
    assert all(
        chart[key] == wire[key]
        for key in ("holders", "seed", "manifest_sha256", "priorities", "layers")
    )
    runs = [collision(n, d, t, ldc) for n in (1, 2) for d, t in PANEL]
    runs.append(collision(2, 0.7, 76, ldc, True))
    runs.extend(collision(2, 0.58, 78, ldc, split) for split in (False, True))
    runs.append(collision(2, 0.86, 78, ldc))
    return dict(
        source=sha256(raw).hexdigest(),
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        level=4,
        seed=chart["seed"],
        window=chart["holders"][98:104],
        sweep_counts=len(chart["layers"]),
        trials=runs,
        clock=clock(2, ldc),
    )


if __name__ == "__main__":
    import os

    cli(lambda mounted: read(mounted, os.getenv("LDC_ROOT")), __file__)
