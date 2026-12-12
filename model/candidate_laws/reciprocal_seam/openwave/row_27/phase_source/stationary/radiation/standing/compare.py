"""Finite readings on a freely advancing stationary ensemble and two controls."""

import argparse
import json
from pathlib import Path
import numpy as np

from .. import flight as f
from . import modes, work

HERE = Path(__file__).resolve().parent
HORIZON = 188
CROP = 448
OFFSETS = np.vstack((np.zeros((1, 2), int), modes.U))
CHECKS = np.array([0, 2, 4, 16, 32, 64, 96, 128, 160])
assert CROP > HORIZON + max(f.ROW) and 2 * CROP + 1 < f.PERIOD


def survey(harmonic):
    centres = np.column_stack((CHECKS, 0 * CHECKS))
    xy = centres[:, None, :] + OFFSETS
    b, z = modes.features(xy, harmonic=harmonic)
    q = (z - f.H * b / 2).reshape(len(centres), 7, -1)
    b = b.reshape(len(centres), 7, -1)
    # Half of each positive seam contribution assigned to each endpoint.
    ev = np.sum(b[:, 0] ** 2, axis=1)
    dq = q[:, 1:] - q[:, :1]
    plus = b[:, 1:] + b[:, :1]
    work = (
        f.H / (2 * f.K) * (2 * ev / 3 + np.sum(dq**2 + plus**2 / 36, axis=(1, 2)) / 2)
    )
    return dict(x=CHECKS.tolist(), B2=ev.tolist(), work=work.tolist())


def kernel(r):
    # Two seven-face receiving apertures.
    stations = np.array([[r - 1, 2], [int(f.BETA * r) - 1, 2]])[:, None, :] + OFFSETS
    faces = np.column_stack((f.ROW, 0 * f.ROW))
    flat = stations.reshape(-1, 2)
    return f.lens.green(f.END, faces, flat)


def bearing(base, diff):
    def moment(clock, aperture):
        grad = aperture[:, :, 1:] @ (modes.U @ modes.BASIS) / 3
        dt = np.gradient(clock[:, :, 0], axis=0)
        return -np.einsum("ti,tij->ji", dt, grad)

    x, y = moment(base, base)
    dx, dy = moment(base, diff) + moment(diff, base + diff)
    assert min(y) > 0 and min(y + dy) > 0
    return np.arctan2(y * dx - x * dy, x * (x + dx) + y * (y + dy))


def effects(g, r, var, width=96, turns=2, weak=False):
    raw, j = f.incoming(turns, weak)
    direct = f.lens.smooth(raw, width)
    level = np.expm1(-(turns**2) * var / (2 * f.K**2))
    J = j[:, None] * np.ones_like(level)

    def transfer(current):
        v = f.lens.smooth(f.propagate(g, current), width)
        return v.reshape(f.END + 1, 2, 7)

    delta = transfer(J * level)
    aperture = f.lens.smooth(f.lens.signal(f.END)[:, 2 + OFFSETS[:, 1]], width)
    base = aperture[:, None, :] + transfer(J) / f.SLOTS
    # Exact difference for one uniform draw per shot.
    diff = delta / f.SLOTS
    y = base[:, :, 0]
    dv = diff[:, :, 0]
    t = np.arange(f.END + 1)
    time = t @ (y * y) / np.sum(y * y, axis=0)
    delay = np.sum((t[:, None] - time) * dv * (2 * y + dv), axis=0) / np.sum(
        (y + dv) ** 2, axis=0
    )
    # Preserve the sign of arbitrarily small horizontal differences before
    # forming the angle, including for the two control preparations.
    angle = bearing(base, diff)
    small = f.readings(r, direct, delta.reshape(f.END + 1, -1)[:, [0, 7, 4, 1]])
    prediction = (
        f.GAIN * turns**4 * f.V ** (turns**2) * modes.coefficient() / (4 * f.K**3)
    )
    secant = -f.C * prediction / (f.BETA * r * r)
    local = -f.C * prediction / r**2
    return dict(
        width=width,
        blank=time.tolist(),
        delay=delay.tolist(),
        bearing=angle.tolist(),
        slopes=small,
        delay_ratio=(delay * f.SLOTS * r * np.array([1, f.BETA]) / prediction).tolist(),
        angle_ratio=(angle * f.SLOTS * np.array([1, f.BETA**2]) / local).tolist(),
        secant_ratio=small["theta"] / secant,
        local_ratio=small["local"] / local,
    )


def run():
    xy = np.column_stack((f.ROW, 0 * f.ROW))
    kernels = {r: kernel(r) for r in f.RANGES}
    readings = {}
    for harmonic in (0, -1, 1, 2):
        b, _ = modes.features(xy, harmonic=harmonic)
        var = (b * b).sum(axis=1)
        trial = survey(harmonic)
        trial["runs"] = {str(r): effects(g, r, var) for r, g in kernels.items()}
        if harmonic == 0:
            r = f.RANGES[-1]
            trial["checks"] = dict(
                short=effects(kernels[r], r, var, width=64),
                weak=effects(kernels[r], r, var, weak=True),
                one_turn=effects(kernels[r], r, var, turns=1),
            )
        readings[str(harmonic)] = trial
    radial, matched = work.total(f.PERIOD, CROP)
    return dict(
        total_work=dict(radial=radial, matched=matched),
        visibility=f.V,
        slots=f.SLOTS,
        horizon=HORIZON,
        predicted_B2_radius=modes.coefficient(),
        experiments=readings,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    verify = parser.parse_args().verify
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run()
    if verify:
        f.verify(data, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified centre calibration, stationary work and four aperture comparisons."
        )
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
