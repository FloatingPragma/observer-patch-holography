"""A point pilot across a chord in the measured standing radiation ensemble."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import flight as f
from ..standing import compare as c, modes as m

T = 368
SIZE = 520
OFF = c.OFFSETS
S = np.sqrt(3) / 2
L = np.arctanh(S)
RADII = (32, 48, 64)
WIDTHS = (32, 40, 48, 64, 96)
OUT = Path(__file__).with_name("readings.json")


def variance(size=SIZE, harmonic=0):
    """Sum equal-frequency modes in two matrix products on the axial square."""
    _, weight, _, k = m.modes()
    angular = np.ones(k.shape[:2]) if not harmonic else m.angular(k[:, :, 0], harmonic)
    u = np.arange(-size // 2, size // 2)[:, None]
    v = np.zeros((size, size))
    for phase, w, ang in zip(k, weight, angular, strict=True):
        x, y = phase[: m.NA // 2].T
        a = np.hstack((np.cos(u * x), np.sin(u * x)))
        b = np.vstack((np.cos(u * y).T, -np.sin(u * y).T))
        profile = (a * np.tile(ang[: m.NA // 2], 2)) @ b
        v += w * (profile * (2 / m.NA)) ** 2
    return v


def coefficient(w):
    return w**4 * f.V ** (w * w) * m.coefficient() / (8 * f.H * f.K**3)


def contrast(v, w):
    return -(w * w * f.V ** (w * w) / (2 * f.K)) * np.expm1(-(w * w) * v / (2 * f.K**2))


def stiffness(x):
    y = 6 * x[1:-1, 1:-1]
    for u in (
        x[:-2, 1:-1],
        x[2:, 1:-1],
        x[1:-1, :-2],
        x[1:-1, 2:],
        x[:-2, 2:],
        x[2:, :-2],
    ):
        y -= u
    return y


def propagate(v, r, w=2, end=T, reverse=False, launch=None):
    half = len(v) // 2
    assert 2 * (half - r - 2) > end and end + r + 1 < c.CROP
    p, q = np.array([[r, -r], [0, r]]) + half
    if launch is not None:
        assert 0 < launch < r
        p = np.array([launch, -launch]) + half
    if reverse:
        p, q = q, p
    loc = tuple((q + OFF).T)
    chi = contrast(v, w)
    old, b, dold, d = [np.zeros_like(v) for _ in range(4)]
    b[tuple(p)] = -6 * f.H
    b[tuple((p + m.U).T)] = f.H
    read = np.zeros((2, end + 1, 7))
    sl = np.s_[1:-1, 1:-1]
    for n in range(1, end + 1):
        read[0, n] = b[loc]
        read[1, n] = d[loc]
        dold[sl] = 2 * d[sl] - dold[sl] - f.H * stiffness(f.H * d - chi * b)
        old[sl] = 2 * b[sl] - old[sl] - f.H**2 * stiffness(b)
        old, b = b, old
        dold, d = d, dold
    return read, local_ruler(v[tuple(q)], r, w)["edge"]


def measurement(raw, r, w, width):
    traces, edge = raw
    y, z = [f.lens.smooth(x, width) for x in traces]
    t = np.arange(len(y))
    a, b = y[:, 0], z[:, 0]
    base = t @ (a * a) / (a @ a)
    dt = 2 * ((t - base) * a) @ b / (a @ a)
    da = np.gradient(a)
    lag = -(da @ b) / (da @ da)

    def flux(clock, aperture):
        return -np.gradient(clock[:, 0]) @ (aperture[:, 1:] @ (m.U @ m.BASIS) / 3)

    x, v = flux(y, y)
    dx, dv = flux(y, z) + flux(z, y)
    bearing = -(v * dx - x * dv) / (x * x + v * v)
    pred = coefficient(w)
    return dict(
        width=width,
        arrival=base,
        delay=dt,
        lag=lag,
        bearing=bearing,
        reference=pred,
        edge=edge,
        delay_ratio=f.C * dt / (2 * L * pred),
        lag_ratio=f.C * lag / (2 * L * pred),
        bearing_ratio=r * bearing / (np.sqrt(3) * pred),
        mass_delay=(f.C * dt - 2 * S * edge) / (4 * (L - S)),
        mass_bearing=r * bearing / (2 * np.sqrt(3)),
    )


def local_ruler(v, r, w):
    """Two counts, contact only at the station. Unit pilot, both signs."""
    b = -6 * f.H
    arg = w * b / f.K
    current = w / 2 * f.V ** (w * w) * np.sin(arg) * np.expm1(-w * w * v / (2 * f.K**2))
    second = -6 * f.H * current
    chi = second * w / (6 * f.H * f.K * np.sin(arg))
    return dict(B1=b, second=second, edge=r * chi / (2 * f.H))


def trial(r, v, w=2):
    raw = propagate(v, r, w)
    return dict(
        radius=r,
        turns=w,
        local=local_ruler(v[len(v) // 2, len(v) // 2 + r], r, w),
        readings=[measurement(raw, r, w, width) for width in WIDTHS],
    )


def interval(v):
    """Unequal radii. A second mark eight local records later on matched copies."""
    near, far = 32, 64
    raw, _ = propagate(v, far, launch=near)
    y, z = [f.lens.smooth(x[:, 0], 64) for x in raw]

    # Stationarity translates the whole signed response, including late waves.
    def arrival(mark):
        t = np.arange(len(y)) + mark
        time = t @ (y * y) / (y @ y)
        dtime = 2 * ((t - time) * y) @ z / (y @ y)
        return dict(mark=mark, arrival=time, delay=dtime)

    first, second = arrival(0), arrival(8)
    return dict(
        near=near,
        far=far,
        first=first,
        second=second,
        spacing=8,
        predicted_log_frequency=coefficient(2) / 2 * (1 / far - 1 / near),
        translated_log_frequency=(first["delay"] - second["delay"])
        / (second["arrival"] - first["arrival"]),
    )


def run():
    v = variance()
    assert T + max(RADII) + 1 + 8 < c.CROP
    data = dict(
        horizon=T,
        period=f.PERIOD,
        slots=(T + 1 + 8) * f.PERIOD**2,
        predicted_mass=coefficient(2) / 2,
        unequal=interval(v),
        radial=[trial(r, v) for r in RADII],
        one_turn=trial(64, v, 1),
        controls=[dict(harmonic=h, **trial(64, variance(harmonic=h))) for h in (-1, 1)],
    )
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    verify = parser.parse_args().verify
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run()
    if verify:
        f.verify(data, json.loads(OUT.read_text()))
        print("Verified two-count ruler, aperture, station clocks and controls.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
