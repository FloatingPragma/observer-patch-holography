"""Blank-subtracted phase work, seam momentum and its traction at a free cut."""

import argparse
import json
from fractions import Fraction
from math import factorial
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
AXES = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
U = np.array(AXES) @ np.array([[1, 0], [0.5, np.sqrt(3) / 2]])


def chart(n):
    d = np.arange(n)
    f = (d + n // 2) % n - n // 2
    x, y = f[:, None], f[None, :]
    r = x * x + x * y + y * y
    a = np.pi * d / n
    lam = 4 * (
        np.sin(a[:, None]) ** 2 + np.sin(a[None, :]) ** 2 + np.sin(a[:, None] - a) ** 2
    )
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    return r, lam, 1 / np.sinc(theta / np.pi)


def shift(x, i):
    a, b = AXES[i]
    return np.roll(x, (-a, -b), axis=(0, 1))


def gradient(z):
    return np.stack([shift(z, i) - z for i in range(6)], axis=-1)


def lap(z):
    return -gradient(z).sum(axis=2)


def step(z, b):
    v = b - lap(z) / 3
    return z + v / 3, v


def work_flux(z, b):
    w, p = step(z, b)
    e = gradient(z)
    j = -(2 * p[:, :, None] + gradient(p)) * (e + gradient(w)) / 36
    return (b * p + (e * e).sum(axis=2) / 2) / 6, j


def pressure(z, b):
    # T[i,j] is the outgoing vector of momentum per paired comparison.
    e = gradient(z)
    hz = -e.sum(axis=2)
    p = b - hz / 3
    dz = e @ U / 3
    s = b * b + p * p
    out = []
    for i, a in enumerate(U):
        u = e[:, :, i]
        isotropic = (s + shift(s, i)) / 12 - (
            np.sum(e * shift(e, i), axis=2) + u * (shift(hz, i) - hz)
        ) / 6
        out.append(
            (u[:, :, None] * (dz + shift(dz, i)) / 2 + isotropic[:, :, None] * a) / 3
        )
    return np.stack(out, axis=2)


def filter_modes(x, gain):
    return np.fft.ifft2(np.fft.fft2(x) * gain).real


def cost(z, b, lam, gain):
    q = np.fft.fft2(z - b / 6, norm="ortho")
    p = np.fft.fft2(b, norm="ortho")
    return np.sum((lam * abs(q) ** 2 + (1 - lam / 36) * abs(p) ** 2) * gain) / 6


def ledger(z, b):
    w, j = work_flux(z, b)
    _, prev = work_flux(z - b / 3, b + lap(z - b / 3) / 3)
    return w, j, 3 * (j @ U), 3 * (prev @ U), pressure(z, b)


def split(z, b, gain, alpha):
    # Symmetric product of two separately filtered linear solutions.
    def pair(a):
        return np.stack([filter_modes(x, gain**a) for x in (z, b)])

    left = pair(alpha)
    if alpha == 0:
        left = np.stack([z, b])
    if alpha == 0.5:
        return ledger(*left)
    right = pair(1 - alpha)
    # A mixed coefficient by polarization. Direct floating subtraction can
    # leave roundoff in zero entries, so also test the analytic support.
    return tuple(
        (a - c) / 4
        for a, c in zip(ledger(*(left + right)), ledger(*(left - right)), strict=True)
    )


def cuts(radius, mask, stress):
    n = len(mask)
    i, j = np.where(mask)
    xy = np.stack([(x + n // 2) % n - n // 2 for x in (i, j)], axis=-1) @ U[:2]
    total = 0
    absolute = 0
    count = 0
    for d, a in enumerate(U):
        selected = ~shift(mask, d)[i, j]
        mid = xy[selected] + a / 2
        tr = stress[i[selected], j[selected], d]
        total += np.sum(mid * tr)
        absolute += (radius + 0.5) * np.linalg.norm(tr, axis=1).sum()
        count += int(selected.sum())
    return dict(edges=count, signed=float(total), bound_read=float(absolute))


def variation(z, b, lam):
    # Spectral derivative of the actual positive branch. Unit area and
    # electric weights, fixed integrated flux and canonical stream.
    face = np.zeros_like(b)
    seam = np.zeros((*b.shape, 3))
    s, w = np.polynomial.legendre.leggauss(16)
    for x, weight in zip((1 + s) / 2, w / 2, strict=True):
        coeff = 1 / (1 - (1 - x * x) * lam / 36)
        p = filter_modes(b, coeff)
        stream = filter_modes(z, coeff)
        y = lap(stream)
        field = gradient(stream)[:, :, :3]
        dp = gradient(p)[:, :, :3]
        face += weight * ((p - y / 6) ** 2 - (x * y / 6) ** 2) / 6
        seam += weight * ((field - dp / 6) ** 2 - (x * dp / 6) ** 2) / 6
    return face, seam


def tail(d):
    if d <= 0:
        raise ValueError("At least one spare stencil layer required.")
    return Fraction(2 * factorial(d) ** 2, 3 * factorial(2 * d + 1))


def bound(radius):
    d = radius - 8
    geo = Fraction(4, 3 * 4**d) ** 2
    return dict(
        variation=str(geo),
        area_force=str(4 * (Fraction(radius) + Fraction(1, 2)) * geo),
        exterior_work=str(tail(d + 1) ** 2),
        traction=str(48 * (Fraction(radius) + Fraction(1, 2)) * tail(d) ** 2),
    )


def run():
    # An asymmetric simultaneous electric and magnetic launch, right up to radius four.
    r, lam, gain = chart(192)
    q = np.zeros_like(r, dtype=float)
    u = q.copy()
    q[4, 0], q[1, -2] = 1, -2
    u[4, 0], u[-2, 4] = 2, 1
    b = lap(u)
    z = q + b / 6
    W = cost(z, b, lam, gain)
    rows = []
    for t in range(3):
        face, seam = variation(z, b, lam)
        for alpha in [0, 0.5]:
            w, _, _, _, T = split(z, b, gain, alpha)
            np.testing.assert_allclose(w.sum(), W, rtol=1e-13)
            row = dict(age=t, alpha=alpha)
            for R in (4, 8, 9, 12, 16):
                reading = cuts(R, r <= R**2, T / W)
                if R >= 9:
                    assert (
                        reading["bound_read"]
                        <= float(Fraction(bound(R)["traction"])) + 1e-14
                    )
                if alpha == 0 and R >= 9:
                    assert reading["bound_read"] == 0
                reading["outside"] = float(np.sum(abs(w[r > R**2])) / W)
                if alpha == 0:
                    belt = r > (R - 1) ** 2
                    reading["face_variation"] = np.sum(abs(face[belt])) / W
                    reading["seam_variation"] = np.sum(abs(seam[belt])) / W
                    if R >= 9:
                        assert max(
                            reading[k] for k in ("face_variation", "seam_variation")
                        ) <= float(Fraction(bound(R)["variation"]))
                row[str(R)] = reading
            rows.append(row)
        z, b = step(z, b)
    # Independent magnetic control on the outer cut.
    z.fill(0)
    b.fill(0)
    b[16, 0] = 1
    b[0, 0] = -1
    edge = split(z, b, gain, 0)[-1][16, 0, 0, 0]
    return dict(
        work=W,
        age_tests=rows,
        outer_magnetic=edge,
        limits={str(i): bound(i) for i in (9, 10, 11, 12, 16)},
    )


def verify(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k, v in a.items():
            verify(v, b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            verify(x, y)
    elif isinstance(a, str):
        assert a == b
    else:
        np.testing.assert_allclose(a, b, rtol=1e-8, atol=1e-14)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = run()
    if args.verify:
        if not __debug__:
            raise RuntimeError("Assertions required")
        verify(data, json.loads((HERE / "readings.json").read_text()))
        print("Verified free phase work and seam traction.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
