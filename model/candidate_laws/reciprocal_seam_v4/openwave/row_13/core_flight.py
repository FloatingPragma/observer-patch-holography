"""Compressed free evolution of the three-stock experiment, including wall loss."""

import json
from math import ceil, floor, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

from . import fragment_flight as flight

OUT = Path(__file__).with_suffix(".json")
WRITES = 1400
RADIUS = 64
SCALE = 10**12
NORM_ALLOWANCE = 1e-6
PROB_ALLOWANCE = 1e-7


def run(exe, radius, n, sign=1, electric=True, gap=20):
    """Return exit norm squared and retained compact norm squared by write."""
    assert 2 <= radius <= RADIUS and sign in (-1, 1)
    assert 1 <= n <= WRITES and gap >= 2
    _, times, _ = flight.work_order.chart()
    slots = times[220 - radius : 222 + radius]
    text = (
        f"{radius} {n} {sign} {int(electric)} {gap}\n"
        + " ".join(map(str, slots))
        + "\n"
    )
    phases = np.exp(-1j * np.arange(-47 * radius, 47 * radius + 1) / 108)
    text += " ".join(f"{c.real} {c.imag}" for c in phases) + "\n"
    text += " ".join(
        f"{c.real} {c.imag}" for d in range(-40, 41) for c in flight.rotations(d)
    )
    out = subprocess.run([exe], input=text, text=True, capture_output=True, check=True)
    data = np.fromstring(out.stdout, sep=" ").reshape(n, 2)
    assert (data >= 0).all() and (data.sum(axis=1) <= 1 + PROB_ALLOWANCE).all()
    return data


def compile_exe(folder):
    exe = Path(folder) / "core_flight"
    subprocess.run(
        [
            "c++",
            "-O3",
            "-ffp-contract=off",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-Werror",
            str(Path(__file__).with_suffix(".cpp")),
            "-o",
            exe,
        ],
        check=True,
    )
    return exe


def split(n, right=404, left_s=406):
    """Unmeasured C and CL pair on disjoint intervals, separated by a vacant place."""
    _, times, _ = flight.work_order.chart()
    assert right + 1 < left_s <= 425 and right >= 375
    left = 268
    x, y = np.triu_indices(right - left + 1, k=1)
    x = np.tile(x + left, 2)
    y = np.tile(y + left, 2)
    m = len(x) // 2
    lc = np.arange(2 * m) < m
    # Pair order LC, CL. The lone C always sees incoming -5.
    price = np.where(
        lc, -27 * (x - 346) + 11 * (y - 346), 5 * (x - 346) - 21 * (y - 346)
    )
    phase = np.exp(-1j * price / 108)
    z = np.arange(left_s, 450)
    pz = np.exp(-1j * 9 * (z - 446) / 108)
    A, B, C, D = flight.rotations(9)
    steps = []
    for t in range(7):
        op = sparse.diags(phase, format="csr")
        for i, p in enumerate((x, y)):
            if i == 0:
                u = np.flatnonzero((times[p] == t) & (y > p + 1))
                v = u + right - x[u] - 1
            else:
                u = np.flatnonzero((times[p] == t) & (y < right))
                v = u + 1
            assert np.all(p[v] == p[u] + 1)
            if i == 0:
                pair = np.flatnonzero(lc & (times[p] == t) & (p + 1 == y))
                u, v = np.r_[u, pair], np.r_[v, pair + m]
            a, b, c, d = flight.rotations(price[v] - price[u])
            op = op + op @ sparse.csr_matrix(
                (np.r_[a - 1, b, c, d - 1], (np.r_[u, u, v, v], np.r_[u, v, u, v])),
                shape=op.shape,
            )
        steps.append((op, np.flatnonzero(times[z[:-1]] == t)))
    pair = ((x == 346) & (y == 347) & ~lc).astype(complex)
    single = (z == 446).astype(complex)
    loss = 0.0
    min_gap = 1.0
    min_far = 1.0
    lo_id = np.flatnonzero(x == left)
    hi_id = np.flatnonzero(y == right)
    for i in range(n):
        t = i % 7
        if t == times[left - 1]:
            loss += np.linalg.norm(pair[lo_id]) * 1.58
        if t == times[right]:
            loss += np.linalg.norm(pair[hi_id]) * 1.58
        if t == times[left_s - 1]:
            loss += abs(single[0]) * 1.58
        op, ids = steps[t]
        pair = op @ pair
        a, b = single[ids], single[ids + 1]
        single[ids], single[ids + 1] = A * a + B * b, C * a + D * b
        single *= pz
        min_far = min(min_far, np.sum(abs(single[z >= 435]) ** 2))
        min_gap = min(
            min_gap,
            np.sum(abs(single[z >= 425]) ** 2) * np.sum(abs(pair[y <= 375]) ** 2),
        )
    assert abs(np.linalg.norm(single) - 1) < 1e-10
    assert abs(np.linalg.norm(pair) - 1) < 1e-10
    return loss, min_gap, min_far


def bound(data):
    losses, compact = data.T
    prefix = np.cumsum(np.sqrt(losses)) + NORM_ALLOWANCE
    return dict(
        exit_amplitude_upper=ceil(SCALE * prefix[-1]),
        outside_upper=ceil(SCALE * prefix[-1] ** 2),
        mean_preoutside_upper=ceil(SCALE * np.mean(np.r_[0.0, prefix[:-1]] ** 2)),
        gap_upper=ceil(
            SCALE * np.max((np.sqrt(1 - compact + PROB_ALLOWANCE) + prefix) ** 2)
        ),
    )


def control():
    loss, gap, far = split(WRITES)
    err = loss + 0.00005
    return dict(
        omitted_amplitude_upper=ceil(SCALE * err),
        gap50_lower=floor(SCALE * (1 - (sqrt(1 - gap + PROB_ALLOWANCE) + err) ** 2)),
        far435_lower=floor(SCALE * (1 - (sqrt(1 - far + PROB_ALLOWANCE) + err) ** 2)),
    )


def read():
    h, _, manifest = flight.work_order.chart()
    with TemporaryDirectory() as folder:
        exe = compile_exe(folder)
        records = {
            label: bound(run(exe, RADIUS, WRITES, sign))
            for sign, label in [(1, "even"), (-1, "odd")]
        }
    return dict(
        manifest=manifest,
        holders={
            str(i): h[i]
            for i in [156, 157, 220, 221, 222, 285, 286, 291, 346, 347, 434, 435, 446]
        },
        writes=WRITES,
        radius=RADIUS,
        trillionths=records | dict(separated=control()),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
