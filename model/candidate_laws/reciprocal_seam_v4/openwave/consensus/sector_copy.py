"""Adjacent azimuth signs on independent paired guides, with two source controls."""

import json
from pathlib import Path

import numpy as np

from . import screen_return as screen
from . import guide_control as guide
from . import shear_source as shear

OUT = Path(__file__).with_suffix(".json")
DRIVES = {
    "smooth": ((1, 0), (1, 0)),
    "both_alternating": ((0, 1), (0, 1)),
    "y_alternating": ((1, 0), (0, 1)),
    "opposite_extras": ((1, 1), (1, -1)),
}


def sky(q):
    if q <= 0 or q % 2:
        raise ValueError("positive even q required")
    x = np.arange(-q, q + 1)[:, None] / q
    r = np.sqrt(1 - x * x)
    phi = 2 * np.pi * (np.arange(q * q) + 0.25) / (q * q)
    weight = np.where(abs(x) == 1, 0.5, 1) / (2 * q**3)
    return x, r * np.cos(phi), r * np.sin(phi), weight, (-1) ** np.arange(q * q)


def envelope(x, y):
    gap = x * x - y * y - 1 / 8
    return np.where(gap > 0, np.exp(-1 / np.where(gap > 0, gap, 1)), 0)


def norms(order=64):
    """Fixed smooth continuum drives. Use z>=0, x>=y>=0 and eight reflections."""
    t, w = np.polynomial.legendre.leggauss(order)
    top = np.sqrt(7 / 8)
    z = top * (t[:, None] + 1) / 2
    end = np.arccos(1 / (8 * (1 - z * z))) / 2
    angle = end * (t + 1) / 2
    r = np.sqrt(1 - z * z)
    x, y = r * np.cos(angle), r * np.sin(angle)
    mass = top * end * w[:, None] * w * envelope(x, y) * x * x / (2 * np.pi)
    return np.array([mass.sum(), (mass * z * z).sum()])


def transfer(q, records):
    """Columns for x, xz, y, yz. Rows for smooth and alternating receivers."""
    x, y, z, wt, sign = sky(q)
    xx = envelope(x, y) * x * x
    yy = envelope(y, x) * y * y
    moments = np.stack([xx, xx * z * z, yy, yy * z * z], axis=-1)
    # Derivatives in w of the replies to -w²/2 and w³/6 at three stops.
    n = 5 * q
    w = np.arange(-1, 2) / n
    minus, plus = w - 1 / n, w + 1 / n
    scale = -n * screen.ordered(records)[1].imag
    linear = scale * (minus**2 - plus**2) / 2
    quad = scale * (plus**3 - minus**3) / 6
    gain = [-n * (linear[2] - linear[0]) / 2, n**2 * (quad[2] - 2 * quad[1] + quad[0])]
    moments *= wt[..., None] * np.tile(gain / norms(), 2)
    return np.stack(
        [moments.sum((0, 1)), (moments[:, ::2] - moments[:, 1::2]).sum((0, 1))]
    )


def curls(matrix, a, b):
    gains = np.repeat(np.array([a, b]).T, 2, axis=1)
    x, xz, y, yz = (matrix * gains[0] + matrix[::-1] * gains[1]).T
    return (x * yz + xz * y) / 2


def budget(raw, parked, moved, unit):
    """Sum the local loss rates after calibrating each detector independently."""
    contrast = np.subtract(moved, parked)
    if np.any(contrast <= 0) or unit <= 0:
        raise ValueError("need positive detector contrast and template power")
    return float(np.sum(np.subtract(raw, parked) / contrast) / unit)


def parking():
    """Replay the unnormalized 17-stop kicks in two equally weighted slots."""
    # Independent normalization from terminal blank comparisons.
    templates = shear.envelope()
    w = screen.ordered(screen.apparatus(2 * shear.H))
    lag = np.arange(len(w))
    lag = lag[:, None] - lag
    gram = np.where(lag >= 0, w[abs(lag)], w[abs(lag)].conj())
    norms2 = np.diag(templates @ gram @ templates.T).real
    weight = 1 / 16
    unit = 2 * weight * norms2.sum() / 4

    # Full path returns followed by an isometric compression before exponentiating.
    v = guide.returns(shear.H + 1) @ templates.T
    compressed = np.linalg.qr(v, mode="r")

    def loss(h):
        if h == 0:
            return 0.0
        total = 0.0
        for j in range(2):
            for sign in (-1, 1):
                theta = -sign * h * np.sqrt(weight / 2) * np.eye(2)[j]
                mark = guide.ideal(compressed, theta)[1:, 0]
                total += float(np.vdot(mark, mark).real) / 4
        return total

    controls = (0.02, 0.52)
    rows = {}
    for name, pattern in (
        ("smooth", [1, 1]),
        ("alternating", [1, -1]),
        ("extra", [2, 0]),
        ("opposite", [0, 2]),
    ):
        p = np.array([loss(h) for h in pattern])
        raw = controls[0] + (controls[1] - controls[0]) * p
        rows[name] = dict(
            pattern=pattern,
            loss=p.tolist(),
            raw=raw.tolist(),
            subtract_only=float((raw - controls[0]).sum() / unit),
            calibrated=budget(raw, *controls, unit),
        )
    eps = 1e-8
    return dict(
        slot_weight=weight,
        exposure=1,
        template_norms=np.sqrt(norms2).tolist(),
        unit=float(unit),
        parked_and_moved=controls,
        patterns=rows,
        rate_error=eps,
        budget_error=float(4 * eps / ((controls[1] - controls[0] - 2 * eps) * unit)),
    )


def report():
    records = screen.apparatus(4)
    rows = []
    for q in (4, 8, 16, 32):
        matrix = transfer(q, records)
        rows.append(
            dict(
                q=q,
                sweeps_per_unit=5 * q,
                smooth_drive=matrix.tolist(),
                curl={k: curls(matrix, *ab).tolist() for k, ab in DRIVES.items()},
            )
        )
    return dict(
        W1_imag=float(screen.ordered(records)[1].imag),
        phase_erased=float(abs(transfer(4, screen.forget(records))).max()),
        columns=["x", "xz", "y", "yz"],
        denominators=norms().tolist(),
        arms=DRIVES,
        trials=rows,
        parking=parking(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
