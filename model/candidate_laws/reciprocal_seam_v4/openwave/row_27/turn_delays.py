"""A held radial clock comparison for the charged grazing survey."""

import json
from math import asin, pi, sqrt
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
PITCH = OUT.parent.parent / "row_26/turn_pitch.json"
WAVES = OUT.parent.parent / "row_30/waves.json"
RADIUS = 0.25
SPAN = 0.001
WAIT = 0.0002  # common added half time in the synthetic clock comparison


def settings():
    waves = json.loads(WAVES.read_bytes())
    turns = json.loads(PITCH.read_bytes())
    assert waves["manifest_sha256"] == turns["manifest_sha256"]
    assert waves["holders"] == turns["holders"]
    for field in waves["charged"]:
        f = field["f"]
        p = field["transfer"]
        c = sqrt((5 * sum(field["records"][0]["returns"][0]) - 1) / 2)
        rows = [r for r in turns["runs"] if r["f"] == f]
        third = next(r for r in field["records"] if r["pitch"] == 0.4)
        k3 = asin(5 * third["fringes"][1] - 1)
        k = np.array([r["k"] for r in rows] + [k3])
        omega = np.arccos(c - p * (1 - np.cos(k)))
        v = p * np.sin(k) / np.sin(omega)
        b = omega * (1 / (v * np.tan(k)) - 1 / np.tan(omega))
        yield f, p, c, k, omega, v, b


def read(times, v, b):
    """Invert measured half times with a common offset. No radius or slope input."""
    h, c, wait = np.linalg.solve(np.column_stack((np.ones(3), b - 1, v)), v * times)
    if h <= 0:
        raise ValueError("Unresolved spacing")
    return dict(spacing=h, gamma=2 * c / h**2, common_half_wait=wait)


def angular(slopes, alpha):
    y = (slopes[0] - slopes[1]) / (alpha[0] - alpha[1])
    return dict(radial_gain=alpha[0] * y - slopes[0], gamma=y / RADIUS)


def mirror(p, c, omega, span, sign):
    """Synthetic static lapse z=N/N_X, using proper outward distance x."""
    u, w = np.polynomial.legendre.leggauss(24)
    x = span * (1 + u[:, None]) / 2
    z = np.cos(x) + sign * np.sin(x) / sqrt(15)
    local = omega / z
    k = np.arccos(1 + (np.cos(local) - c) / p)
    return (span / 2) * (w @ (np.sin(local) / (p * np.sin(k) * z)))


def panel(f, p, c, k, omega, v, b):
    alpha = omega / (k * v)
    carrier = omega / ((pi + k) * v)
    q = sqrt(1 - RADIUS**2)
    slopes = -q - alpha[:2] * RADIUS**2 / q
    times = mirror(p, c, omega, SPAN, -1)
    w = v * times

    def two(x):
        return 2 * (1 / x[1] - 1 / x[0]) / (b[0] - b[1])

    return dict(
        f=f,
        k=k.tolist(),
        v=v.tolist(),
        b=b.tolist(),
        alpha=alpha.tolist(),
        carrier_alpha=carrier.tolist(),
        synthetic=dict(
            slopes=slopes.tolist(),
            envelope=angular(slopes, alpha),
            carrier=angular(slopes, carrier),
            half_times=times.tolist(),
            two_pitch_gamma=two(w),
            uncorrected_wait_gamma=two(w + WAIT * v),
            three_pitch=read(times + WAIT, v, b),
            reversed_lapse=read(mirror(p, c, omega, SPAN, +1) + WAIT, v, b),
        ),
    )


def report():
    waves = json.loads(WAVES.read_bytes())
    return dict(
        manifest_sha256=waves["manifest_sha256"],
        holders=waves["holders"],
        scope="Local pitch calibrations only. The mirror and bearings are controls.",
        synthetic_radius=RADIUS,
        synthetic_spacing=SPAN,
        synthetic_half_wait=WAIT,
        fields=[panel(*s) for s in settings()],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
