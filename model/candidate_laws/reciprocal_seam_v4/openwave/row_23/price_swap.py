"""Two charged cells. Resolve exchanged and simultaneous line changes locally."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import pair_kick as p

OUT = Path(__file__).with_suffix(".json")
G = np.pi / 4
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
AXES = (X, Y)


def gap(step):
    return np.hypot(2 * G, step)


def frame(step):
    """Low then high. The coefficient on the left position is positive."""
    low = np.array([2 * G, gap(step) - step])
    a, b = low / np.linalg.norm(low)
    return np.array([[a, b], [b, -a]])


def ports(pairs, steps):
    # Exactly one lower in each of the central cells, including its write.
    rows = [pairs.index((i, j)) for i in (4, 5) for j in (6, 7)]
    return np.eye(len(pairs))[:, rows] @ np.kron(*map(frame, steps))


def panel(block):
    """Unconditional rates and means. All misses contribute zero."""
    return dict(
        rates=block.diagonal().real.tolist(),
        signs=[float(np.trace(block @ np.kron(a, b)).real) for a in AXES for b in AXES],
    )


def read(record):
    xx, xy, yx, yy = record["signs"]
    return np.array([xx + yy + 1j * (xy - yx), xx - yy - 1j * (xy + yx)]) / 4


def bound(record, differences, err=0.0):
    ll, lh, hl, hh = record["rates"]
    lower = np.maximum(0, abs(read(record)) - err / np.sqrt(2))
    upper = np.array([lh + hl, ll + hh]) + 2 * err
    return float(np.linalg.norm(differences * lower / np.sqrt(upper)))


def prepare(links, bias):
    s, pairs, _ = p.guide(links, bias)
    steps = [p.c.increments(p.sharp(s, pairs, k), G)[0] for k in (0, 1)]
    return s, ports(pairs, steps), steps


def trial(links, bias):
    s, v, steps = prepare(links, bias)
    left, right = map(gap, steps)
    diff = np.array([left - right, left + right])
    start = v[:, 2]
    stop = s.evolve(2, start)
    h = s._generator(s.layers[0])

    def observed(state):
        a = v.T @ state
        return panel(np.outer(a, a.conj()))

    # Equal whole A prices remain coherent after the sharp, unread supplier.
    val, rot = np.linalg.eigh(h)
    amp = rot.T @ stop
    blocks = np.outer(amp, amp.conj()) * (abs(val[:, None] - val) < 1e-9)
    projected = rot.T @ v
    omit = [k for k in s.layers[1] if s.edges[k] != p.EDGES[5]]
    bypass = expm(-1j * s._generator(omit)) @ s.evolve(1, start)
    r = observed(stop)
    z, _ = read(r)
    return dict(
        bias=bias,
        increments=steps,
        gaps=[left, right],
        reversal_work=float(-diff[0]),
        mean_work=float(np.vdot(stop, h @ stop).real - start @ h @ start),
        count2=r,
        count3=observed(s.evolve(3, start)),
        sharp=panel(projected.T @ blocks @ projected),
        no_bridge=observed(bypass),
        witness=float(2 * abs(z.imag) - r["rates"][0] - r["rates"][3]),
        supplier_sd_min=bound(r, diff),
        folded_sd_min=bound(r, np.minimum(diff % (2 * np.pi), (-diff) % (2 * np.pi))),
        sd_min_at_error_001=bound(r, diff, 0.001),
    )


def report():
    links = p.c.waves.wiring(False)
    return dict(
        manifest_sha256=p.c.waves.step.PIN,
        holders=p.PATH,
        price_units="radians per active count",
        start="HL on (3028,3031) and (3030,2985)",
        rates=["LL", "LH", "HL", "HH"],
        signs=["XX", "XY", "YX", "YY"],
        trials=[trial(links, b) for b in (0, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
