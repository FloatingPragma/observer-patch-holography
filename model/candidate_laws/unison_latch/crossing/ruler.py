"""Calibrate a two-write gauge ruler from the delivered Latch record alone."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ...chime import ports
from ...unison_loom import reader
from ...unison_reply import front, packet
from .. import acquire

ARM = ("random", 0, 0, 202612743, None)
TOL = 1e-9
PAD = 1e-12
DEPTH = 30
OUTPUT = Path(__file__).with_suffix(".json")


def record():
    for key, _, (info, tape, _) in acquire.load("fit"):
        if key == ARM:
            return info, {k: tape[k][:2] for k in ("lo", "hi", "lab", "close", "rate")}
    raise ValueError("missing ordinary Latch delivery")


def matched(mesh, words, lab):
    """Match slots at both ends independently on each of the two writes."""
    i, j = mesh.pair.T

    def load(a, b):
        mask = lab[:, a] == b[:, None]
        if not np.all(mask.sum(axis=2) == 1):
            raise ValueError("unmatched visit")
        w = words[np.arange(2)[:, None], a, mask.argmax(axis=2)]
        return (w[..., None] // [27, 9, 3, 1]) % 3

    left, right = load(i, j), load(j, i)
    if not np.array_equal(left, right[..., [1, 0, 3, 2]]):
        raise ValueError("asymmetric words")
    f = left[..., 2] - left[..., 0]
    if (abs(f) > 1).any() or not np.array_equal(f, right[..., 0] - right[..., 2]):
        raise ValueError("invalid transfer")
    return f


def decode(mesh, gain, lo, hi, close):
    """Subtract the calibrated outgoing ray. No time-step coefficient enters."""
    m = np.zeros_like(close, dtype=float)
    for k in range(2):
        incoming = 0 if k == 0 else m[0]
        x = (lo[k] + hi[k]) / 2 - incoming
        z = (lo[k] - hi[k]) / 2
        r2 = x**2 + z**2
        if not (np.isfinite(r2) & (z != 0)).all():
            raise ValueError("singular ray")
        power = 1 + 2 * abs(incoming)
        if k == 0:
            angle = z * np.sqrt((1 + power / r2) / 3)
            opening = reader.pulses(ports.H[mesh.port], angle)
        price = gain[k] ** 2 + 2 * incoming * gain[k]
        m[k] = close[k] - x * np.sqrt(1 + (power - price) / r2)
    return opening, m


def central(B):
    return B[:, :3, :3].trace(axis1=1, axis2=2).imag


def envelope(residual, delta_b):
    """Cover [0,1]. Bound changes in the second residual by 64 Δb + 30 Δd."""
    cells = [(0.0, 1.0)]
    for depth in range(DEPTH + 1):
        keep = []
        for lo, hi in cells:
            mid = (lo + hi) / 2
            bound = TOL + PAD + 64 * delta_b + 30 * (hi - mid)
            if np.max(abs(residual(mid))) <= bound:
                if depth == DEPTH:
                    keep.append((lo, hi))
                else:
                    keep.extend([(lo, mid), (mid, hi)])
        if not keep:
            raise ValueError("no compatible drift")
        cells = keep
    return cells[0][0], cells[-1][1]


def fit(mesh, gain, opening, levels):
    """No hand, rate or later record is an argument of this fit."""
    f, g = gain
    m1, m2 = levels
    first, B = reader.loops_and_gradient(mesh, opening)
    y = central(B)
    if not np.max(abs(y)) > 1e-3:
        raise ValueError("unresolved first kick")
    b = float((f - m1) @ y / (y @ y))
    error = float(np.max(abs(m1 - f + b * y)))
    delta_b = float((TOL + PAD + error) / np.max(abs(y)))
    if error > TOL or not 0 < b - delta_b < b + delta_b < 0.4:
        raise ValueError("incompatible kick or outside derivative bounds")
    # Diagonalize the recovered generator once, with no step supplied.
    values, basis = np.linalg.eigh(-1j * (f[:, None, None] * reader.Y - b * B))
    left = opening @ basis

    def step(d):
        links = (left * np.exp(1j * d * values)[:, None, :]) @ reader.adjoint(basis)
        return reader.loops_and_gradient(mesh, links)

    def residual(d):
        return m2 - m1 - g + b * central(step(d)[1])

    lo, hi = envelope(residual, delta_b)
    # Interpolate only for the point estimate. Keep the full outer bounds.
    r = residual(lo)
    step_r = residual(hi) - r
    d = float(lo - (hi - lo) * (r @ step_r) / (step_r @ step_r))
    second_error = float(np.max(abs(residual(d))))
    products = [(b - delta_b) * lo, (b + delta_b) * hi]
    if not (0 < lo <= d <= hi and products[1] < 4 / 9 and second_error <= TOL):
        raise ValueError("no verified stable fit")
    result = dict(
        b=b,
        d=d,
        p=b * d,
        kick_bounds=[b - delta_b, b + delta_b],
        drift_bounds=[lo, hi],
        product_bounds=products,
        max_residuals=[error, second_error],
        no_kick_max=float(np.max(abs(m1 - f))),
        no_drift_max=float(np.max(abs(residual(0)))),
    )
    return result, np.stack([first, step(d)[0]])


def lengths(p):
    spacing = sqrt(2 / (9 * p))
    radius = sqrt(3 * sqrt(3) * 20 / (16 * pi)) * spacing
    return dict(
        spacing=spacing, radius=radius, chord=radius * sqrt(2 - 2 * sqrt(5) / 3)
    )


def report():
    info, t = record()
    mesh = reader.layout(info)
    if mesh.n != 20 or mesh.rings[0][1].shape != (12, 5):
        raise ValueError("expected twelve pentagons")
    gain = matched(mesh, front._words(info)[:2], t["lab"])
    (edge,) = np.flatnonzero((mesh.pair == [8, 18]).all(axis=1))
    if gain[0, edge] != -1:
        raise ValueError("missing crossing")
    opening, m = decode(mesh, gain, t["lo"], t["hi"], t["close"])
    coeff, prediction = fit(mesh, gain, opening, m)
    # Only now compare the independent loop quadratures.
    z = (t["rate"] - prediction) / sqrt(3)
    return dict(
        receipt=packet.digest(acquire.paths("fit")[0]),
        data=packet.digest(acquire.paths("fit")[1]),
        words=info["records_sha256"],
        arm=list(ARM),
        active_writes=[1, 2],
        edge_8_18=int(edge),
        gains_8_18=gain[:, edge].tolist(),
        central_8_18=m[:, edge].tolist(),
        tolerance=TOL,
        numerical_pad=PAD,
        dyadic_depth=DEPTH,
        fit=coeff,
        loop_holdout=[
            dict(
                count=r.size,
                chi2=float(np.sum(r**2)),
                max_abs_z=float(np.max(abs(r))),
            )
            for r in z
        ],
        no_drift_loop_chi2_write2=float(np.sum((t["rate"][1] - prediction[0]) ** 2) / 3),
        lengths_per_period=lengths(coeff["p"]),
        lower=lengths(coeff["product_bounds"][1]),
        upper=lengths(coeff["product_bounds"][0]),
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
