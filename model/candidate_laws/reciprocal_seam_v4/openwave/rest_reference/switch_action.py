"""Read both contact means and the cyclic phase from stationary charge profiles."""

import json
from hashlib import sha256

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from . import charge_energy as c

G = np.pi / 4


def decode(start, repeated, prices, leaf, odd):
    """One active link in a known neutral parity. Use lower locations only."""
    other = 3 - leaf
    wait = start[other]
    d = (prices[leaf] - prices[0]) / 2
    w = np.hypot(G, d)
    base = prices[0] + d + G
    inactive = prices[other] + 2 * G * odd
    z = start[0] - start[leaf]
    z2 = repeated[0] - repeated[leaf]
    projection = (z + (z2 - z) / (4 * np.sin(w) ** 2)) * w**2 / d
    mean = wait * inactive + (1 - wait) * base - projection
    overlap = wait * np.exp(-1j * inactive) + np.exp(-1j * base) * (
        (1 - wait) * np.cos(w) + 1j * projection * np.sin(w) / w
    )
    return dict(
        mean=float(mean), modulus=float(abs(overlap)), angle=float(-np.angle(overlap))
    )


def record(s, h, v, odd):
    detect = (np.array(s.words) == 5).T.astype(float)
    prices = detect @ s.electric / 2
    origin = v.copy()
    readings = []
    boundary = []
    for gen, (_, leaf) in zip(h, s.edges, strict=True):
        turn = expm(-1j * gen)
        after = turn @ v
        # Both odd-sign detectors act on separately terminated copies
        # of the same boundary. No analyzer acts during free evolution.
        boundary.append(
            [float(np.linalg.norm(after - after[perm]) ** 2 / 4) for perm in s.swaps]
        )
        start = detect @ abs(v) ** 2
        np.testing.assert_allclose(start, detect @ abs(after) ** 2, atol=1e-13, rtol=0)
        doubled = detect @ abs(turn @ after) ** 2
        marked = sum(detect @ abs(turn @ (mask * after)) ** 2 for mask in detect)
        report = decode(start, doubled, prices, leaf, odd)
        direct = float(np.vdot(v, gen @ v).real)
        assert abs(report["mean"] - direct) < 1e-12
        readings.append(
            dict(
                leaf=leaf,
                start=start.tolist(),
                repeated=doubled.tolist(),
                marked=marked.tolist(),
                direct=direct,
                **report,
            )
        )
        v = after
    assert abs(abs(np.vdot(origin, v)) - 1) < 1e-12
    return dict(
        visits=readings,
        odd_by_switch=boundary,
        work=readings[1]["mean"] - readings[0]["mean"],
        duration=sum(r["mean"] for r in readings),
        phase=sum(r["angle"] for r in readings),
    )


def panel(ref, clock):
    s, _ = c.launch_floor.setup(ref["setting"])
    h, u, _ = c.lapse.visits(s)
    # Choose the lowest phase within each parity by the calibrated sweep.
    rank = np.eye(6)[
        [s.words.index(tuple({0: 4, 4: 0, 5: 5}[x] for x in w)) for w in s.words]
    ]
    lines = []
    for odd in (0, 1):
        _, x = np.linalg.eigh((-1) ** odd * rank)
        x = x[:, -3:]
        z, y = np.linalg.eig(x.T @ u @ x)
        ray = x @ y[:, np.argmin((-np.angle(z)) % (2 * np.pi))]
        lines.append(record(s, h, ray, odd))
    delta = lines[1]["phase"] - lines[0]["phase"]
    cost = lines[1]["duration"] - lines[0]["duration"]
    transition = clock["initial"]["read"]
    return dict(
        setting=ref["setting"],
        even=lines[0],
        odd=lines[1],
        phase_gap=delta,
        duration_gap=cost,
        correction=delta - cost,
        predictions=[float(transition * np.cos(n * delta)) for n in (1, 22, 23)],
    )


def read(mounted=False):
    if mounted:
        raise ValueError("Uses deposited calibration only")
    paths = [
        c.ROOT / "rest_reference" / (k + ".json")
        for k in ("charge_energy", "transition_clock")
    ]
    raw = [p.read_bytes() for p in paths]
    ref, clock = map(json.loads, raw)
    assert clock["charge_energy_sha256"] == sha256(raw[0]).hexdigest()
    return dict(
        release=ref["release"],
        run=ref["run"],
        manifest_sha256=ref["manifest_sha256"],
        inputs={p.name: sha256(b).hexdigest() for p, b in zip(paths, raw, strict=True)},
        sweeps=[1, 22, 23],
        panels={
            key: panel(v, clock["panels"][key]) for key, v in ref["panels"].items()
        },
    )


if __name__ == "__main__":
    cli(read, __file__)
