"""Independent local calibration of a marked beam in standing radiation."""

import argparse
import json
from pathlib import Path
import numpy as np
from science.standing_beam import beam
from .. import optics as t

OUT = Path(__file__).with_name("readings.json")
SIZE = 568
END = 352
WIDTHS = (32, 48, 64, 96)
RANGES = (40, 48, 56, 64)


def field(v, w=2):
    return t.local_ruler(v, 1, w)["edge"] * (2 * t.f.H)


def trial(cf, r, turns=2, margin=1):
    half = len(cf) // 2
    i, j = np.ogrid[-half:half, -half:half]
    zone = (abs(j) <= r if turns == 4 else abs(j) < r) & (
        abs(2 * i + j - r) < 2 * r * margin
    )
    data = beam.transmit(cf * zone, r, END)
    pred = t.coefficient(turns)

    def read(width, frac=1 / 3):
        z = beam.compare(data, r, width, frac)
        z.update(
            time_ratio=z["delay"] * t.f.C / (2 * t.L * pred),
            tilt_ratio=-r * z["angle"] / (2 * np.sqrt(3) * pred),
        )
        return z

    return dict(
        r=r,
        slots=int(zone.sum()) * (END + 1),
        pred=pred,
        rows=[read(width) for width in WIDTHS],
        narrow=read(48, 0.25),
        wide=read(48, 0.5),
    )


def angular(angle):
    """Continuum angular quadrature at the standing source's spectral nodes."""
    lam, weight, _, _ = t.m.modes()
    a = np.asarray(angle)
    n = np.stack([np.cos(a), np.sin(a)], axis=-1)
    perp = np.stack([-np.sin(a), np.cos(a)], axis=-1)
    dirs = t.m.U[:3] @ t.m.BASIS
    k = np.sqrt(lam / 1.5)[:, None] * n[..., None, :]
    for _ in range(6):
        dot = k @ dirs.T
        grad = 2 * np.sin(dot) @ dirs
        hess = np.einsum("...a,ai,aj->...ij", 2 * np.cos(dot), dirs, dirs)
        residual = np.stack(
            (
                np.sum(4 * np.sin(dot / 2) ** 2, axis=-1) - lam,
                (perp[..., None, :] * grad).sum(axis=-1),
            ),
            axis=-1,
        )
        jac = np.stack((grad, np.einsum("...j,...pji->...pi", perp, hess)), axis=-2)
        k -= np.linalg.solve(jac, residual[..., None])[..., 0]
    assert abs(residual).max() < 3e-15
    length = np.linalg.norm(k, axis=-1)
    u = k / length[..., None]
    v = np.stack((-u[..., 1], u[..., 0]), axis=-1)
    tangent = length[..., None] * (
        v - u * ((v * grad).sum(axis=-1) / (u * grad).sum(axis=-1))[..., None]
    )
    curv = np.einsum("...i,...ij,...j->...", tangent, hess, tangent) / np.linalg.norm(
        grad, axis=-1
    )
    return (1 / (np.pi * curv)) @ weight


def column(x, nodes=32):
    q, w = np.polynomial.legendre.leggauss(nodes)
    top = np.arctan(t.S / np.asarray(x))
    a = top[..., None] * q
    return top * ((angular(a) / np.cos(a)) @ w) / t.m.coefficient()


def limit(frac=1 / 3, nodes=32):
    q, w = np.polynomial.legendre.leggauss(nodes)
    offset = frac * q
    coeff = w * (1 - q * q) ** 6
    f = column(0.5 + offset, nodes)
    return dict(
        frac=frac,
        time_ratio=(coeff @ f) / coeff.sum() / (2 * t.L),
        tilt_ratio=-(coeff @ (offset * f))
        / (coeff @ (offset * offset))
        / (2 * np.sqrt(3)),
    )


def along(v, turns):
    half = len(v) // 2
    a = t.coefficient(turns)
    answer = []
    for r in RANGES:
        j = np.arange(-r, r + 1, 2)
        i = (r - j) // 2
        radii = np.hypot(r / 2, t.S * j)
        edge = t.local_ruler(v[half + i, half + j], radii, turns)["edge"]
        answer.append(
            dict(
                radius=r,
                minimum=min(edge) / a,
                maximum=max(edge) / a,
                values=edge.tolist(),
            )
        )
    return answer


def run():
    v = t.variance(SIZE)
    assert END + max(RANGES) * 1.5 <= t.c.CROP
    assert END + max(RANGES) * 2 < t.f.PERIOD
    result = dict(
        horizon=END,
        source_D=t.m.coefficient(),
        mid_sector_D=angular(np.pi / 6),
        ray_time_ratio=column(0.5) / (2 * t.L),
        ray_tilt_ratio=angular(np.pi / 3) / t.m.coefficient(),
        limits=[limit(f) for f in (1 / 3, 0.25, 0.5)],
    )
    for turns in (2, 4):
        cf = field(v, turns)
        result[str(turns)] = dict(
            along=along(v, turns), runs=[trial(cf, r, turns) for r in RANGES]
        )
    result["centre_block"] = trial(field(v, 2) * outside_centre(64), 64)
    return result


def outside_centre(r):
    i, j = np.ogrid[-SIZE // 2 : SIZE // 2, -SIZE // 2 : SIZE // 2]
    return i * i + i * j + j * j > (r / 4) ** 2


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    check = p.parse_args().verify
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run()
    if check:
        t.f.verify(data, json.loads(OUT.read_text()))
        print(
            "Verified the local calibrations, stationary contours, centroids and phase tilts."
        )
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
