"""The mobile charge and colour probe with a single live electric step."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from . import connected_scale as m

BRIDGE = 99
CHI = 1 / 108
SETTINGS = (0.48, 25 / 24)


def visit(v, bonds, f, cut=BRIDGE, extra=0.0):
    """One registered count including the electric step f on the lower."""
    i, j = cut, cut + 1
    if cut not in bonds:
        m.layer(v, bonds)
        v[:, j:] *= np.exp(-1j * f)
        return
    m.layer(v, [x for x in bonds if x != cut])
    # Gather the incoming states with lower on the bridge. Match their probe
    # coordinates even when the probe itself is at the other end.
    left, right = v[:, i].copy(), v[:, j].copy()
    left[i], left[j] = left[j], 0
    m.layer(v, [cut])
    v[:, j + 1 :] *= np.exp(-1j * f)
    a, h, b = bridge(f)
    v[:, i] = a * left + h * right
    v[:, j] = h * left + b * right
    v[j, i], v[i, i] = v[i, i], 0
    if extra:
        # Counterfactual +extra times E² on this active marked pair at u=1.
        a, h, b = np.exp(-1j * extra) * np.array(bridge(f + 8 * extra))
        v[j, i], v[i, j] = a * left[i] + h * right[i], h * left[i] + b * right[i]


def bridge(f):
    g = np.pi / 4
    r = np.hypot(g, f / 2)
    phase = np.exp(-1j * (g + f / 2))
    s = 1j * np.sin(r) / r
    a = phase * (np.cos(r) + s * f / 2)
    h = phase * s * g
    b = phase * (np.cos(r) - s * f / 2)
    return a, h, b


def start(d, layers):
    v = np.outer(*m.prepare(d, 46))
    prefix = m.p.step.schedule(layers, m.p.N - 1)[2]
    for g in prefix[::-1]:
        m.layer(v, g, True)
    return v, prefix


def ports(v):
    z = np.vdot(v[:, BRIDGE], v[:, BRIDGE + 1])
    return [float(0.5 + z.real), float(0.5 + z.imag)]


def calibrate(zero, on):
    z, y = (complex(a - 0.5, b - 0.5) for a, b in (zero, on))
    return float(np.angle(z * np.conj(y)) / 8)


def pair(v):
    # Joint rates per launch. The odd and quarter-turn signs require the writes.
    left, r = v[100, 99], v[99, 100]
    return [
        float(abs(z) ** 2)
        for z in (left, r, (left - r) / np.sqrt(2), (left - 1j * r) / np.sqrt(2))
    ]


def recover(before, after, winding, xp=np):
    # Recover g and chi directly at the encounter, on 0 < 2*omega < 2pi.
    d = (before[2] - after[2]) / (after[1] - before[1])
    h = xp.sqrt(1 + d * d)

    def plane(v):
        left, r, o, q = v
        x, y, z = left + r - 2 * o, 2 * q - left - r, left - r
        return (z - d * x) / h, y

    a, b = plane(before)
    c, e = plane(after)
    t = xp.atan2(a * e - b * c, a * c + b * e)
    if t < 0:
        t += 2 * xp.pi
    g = t / (2 * h)
    return g, (g * d / (4 * winding) if winding else None)


def simulate(d, f, layers, extra=0.0):
    v, prefix = start(d, layers)
    encounter = []
    for step in range(m.STOP):
        for layer, bonds in enumerate(layers):
            visit(v, bonds, f, extra=extra)
            if step == 0 and layer == 0:
                rates = ports(v)
            if step == 41 and layer <= 1:
                encounter.append(pair(v))
    raw = float(np.linalg.norm(np.tril(v, -1)) ** 2)
    for g in prefix:
        m.layer(v, g)
    assert abs(np.linalg.norm(v) - 1) < 1e-12
    return dict(
        ports=rates,
        encounter=encounter,
        unaligned=raw,
        lower_left=float(np.linalg.norm(np.tril(v, -1)) ** 2),
    )


def read(mounted=False):
    chart = m.p.step.wire(mounted)
    layers = chart["layers"]
    assert chart["cut"] == BRIDGE and BRIDGE in layers[1]
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    saved = json.loads(raw)
    assert all(
        chart[k] == saved[k] for k in ("release", "manifest_sha256", "archive_sha256")
    )
    assert (
        saved["guide_sha256"]
        == sha256(Path(m.p.step.__file__).with_suffix(".json").read_bytes()).hexdigest()
    )
    tests = {}
    for d in SETTINGS:
        tests[str(d)] = {
            "balanced": simulate(d, 0, layers),
            "positive": simulate(d, 8 * CHI, layers),
            "negative": simulate(d, -8 * CHI, layers),
            "changed_price": simulate(d, 10 * CHI, layers),
            "changed_pair": simulate(d, 8 * CHI, layers, CHI / 4),
        }
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        connected_sha256=sha256(raw).hexdigest(),
        tests=tests,
        alias=simulate(SETTINGS[1], 8 * CHI + 2 * np.pi, layers),
    )


if __name__ == "__main__":
    cli(read, __file__)
