"""A charged and a like-background marker meet on the 200-holder guide."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from ..rest_reference import passage as p

# First three follow exploration on this guide. The last four are held settings.
TRIALS = (
    (0.5, 46),
    (1.0, 46),
    (1.1, 46),
    (0.48, 46),
    (25 / 24, 46),
    (0.96, 46),
    (25 / 24, 38),
)
STOP = 83
EDGE = np.arange(p.N)


def prepare(d, center):
    probe = p.spin(1, 0.5 + d, center)[1].sum(1)
    charge = p.spin(1, 0.5, 100)[1].sum(1)
    return p.unit(probe * (EDGE < 68)), p.unit(charge * (EDGE >= 80))


def layer(v, bonds, inverse=False, blocked=False):
    """Rows locate the probe, columns locate the lower. No diagonal occupancy."""
    a = np.asarray(bonds, dtype=int)
    b = a + 1
    left, right = v[a, b], v[b, a]
    hop = (1 - 1j if inverse else 1 + 1j) / 2
    # Away from an encounter each position receives its own balanced gate.
    d = hop * (v[a] - v[b])
    v[a] -= d
    v[b] += d
    d = hop * (v[:, a] - v[:, b])
    v[:, a] -= d
    v[:, b] += d
    # The encounter is a single registered exchange on two occupied ends.
    v[a, a] = v[b, b] = 0
    delta = 0 if blocked else hop * (left - right)
    v[a, b], v[b, a] = left - delta, right + delta


def flight(probe, charge, layers, steps, blocked=False):
    prefix = p.step.schedule(layers, len(probe) - 1)[2]
    v = np.outer(probe, charge)
    for g in reversed(prefix):
        layer(v, g, True, blocked)
    assert np.linalg.norm(np.tril(v)) < 1e-13
    for _ in range(steps):
        for g in layers:
            layer(v, g, False, blocked)
    direct = float(np.linalg.norm(np.tril(v, -1)) ** 2)
    for g in prefix:
        layer(v, g, False, blocked)
    assert abs(np.linalg.norm(v) - 1) < 1e-12
    return v, direct


def independent(probe, charge, steps, ldc):
    """Two equal-marker controls, carrying either ordering into the receiver."""
    i, j = p.coordinates(2)
    both = p.flight(probe[i] * charge[j], 2, steps, ldc)
    a = p.flight(probe, 1, steps, ldc)
    b = p.flight(charge, 1, steps, ldc)
    ports = []
    for u in (a[i] * b[j], a[j] * b[i]):
        other = 1 - float(np.linalg.norm(u) ** 2)
        ports.append(float((np.linalg.norm(both + u) ** 2 + other) / 4))
    # Address frequencies scaled to a binary random-threshold comparison.
    addresses = [float((EDGE / (p.N - 1)) @ abs(v) ** 2) for v in (probe, a, charge, b)]
    return ports, float(np.linalg.norm(a[j] * b[i]) ** 2), addresses


def cell_odd(v):
    return float(np.linalg.norm(v[::2] - v[1::2]) ** 2 / 2)


def trial(chart, d, center, ldc):
    probe, charge = prepare(d, center)
    odd = cell_odd(probe)
    ports, cross, addresses = independent(probe, charge, STOP, ldc)
    v, raw = flight(probe, charge, chart["layers"], STOP)
    transfer = float(np.linalg.norm(np.tril(v, -1)) ** 2)
    assert abs(transfer - (0.5 - ports[0] + ports[1])) < 1e-12
    z = np.vdot(probe[:-2], probe[2:])
    return dict(
        d=d,
        center=center,
        probe_odd=odd,
        reference_ports=ports,
        pitch_ports=[float((1 + c) / 2) for c in (z.real, z.imag)],
        address_rates=addresses,
        independent_cross=cross,
        packet_estimate=(1 - odd) / (1 + odd),
        predicted=0.5 - ports[0] + ports[1],
        lower_left=transfer,
        unaligned=raw,
    )


def read(mounted=False, ldc=None):
    chart = p.step.wire(mounted)
    raw = Path(p.step.__file__).with_suffix(".json").read_bytes()
    saved = json.loads(raw)
    assert all(
        saved[key] == chart[key]
        for key in ("holders", "priorities", "layers", "held", "fixed")
    )
    trials = [trial(chart, d, center, ldc) for d, center in TRIALS]
    test = prepare(25 / 24, 46)
    null, _ = flight(*test, chart["layers"], STOP, blocked=True)
    return dict(
        release=chart["release"],
        level=4,
        seed=chart["seed"],
        manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"],
        guide_sha256=sha256(raw).hexdigest(),
        sweeps=STOP,
        matched_counts=STOP * len(chart["layers"]),
        target_odd=cell_odd(test[1]),
        blocked_lower_left=float(np.linalg.norm(np.tril(null, -1)) ** 2),
        trials=trials,
    )


if __name__ == "__main__":
    import os

    cli(lambda mounted: read(mounted, os.getenv("LDC_ROOT")), __file__)
