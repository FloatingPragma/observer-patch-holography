"""Lower bounds above the bottom of a sweep generator using twenty free returns."""

from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from ...research.free_records.box import cli
from . import phase_price as ports

N = 21
UNIT = 10**7
SPAN = {
    "neutral": (0, 3),
    "positive": (3, 6),
    "together": (0, 6),
    "split": (6, 22),
    "all": (0, 22),
}


def coefficients():
    """Enclose the Fourier moduli and constant of the trigonometric minorant."""
    iv = MPIntervalContext()
    iv.dps = 40
    c0 = iv.pi * (N - 1) / N
    base = floor(float(c0.a) * UNIT)
    assert iv.mpf(base) / UNIT < c0
    upper = []
    for k in range(1, N):
        t = 2 * iv.pi * k / N
        # F_k = - (2π/N) / (1-exp(-i t))
        real = -iv.pi / N
        imag = iv.pi / N * iv.cos(t / 2) / iv.sin(t / 2)
        modulus = iv.sqrt(((N - k) * real) ** 2 + (1 + (N - k) * imag) ** 2) / N
        bound = ceil(float(modulus.b) * UNIT)
        assert iv.mpf(bound) / UNIT > modulus
        upper.append(bound)
    return base, upper


def upper_norm(x, y):
    """Suggest via SVD and certify as an integer matrix inequality."""
    size = len(x)
    r = ceil(float(np.linalg.norm(x + 1j * y, ord=2))) + 1
    a = np.block([[x, -y], [y, x]]).astype(object)
    h = r * r * np.eye(2 * size, dtype=object) - a.T @ a
    prev = 1
    # Positive leading principal minors via fraction-free elimination.
    while len(h):
        pivot = h[0, 0]
        if pivot <= 0:
            raise ValueError("Unresolved singular bound")
        z = h[1:, 1:] * pivot - h[1:, :1] * h[:1, 1:]
        if np.any(z % prev):
            raise ArithmeticError("Non-integral minor")
        h = z // prev
        prev = pivot
    return r + 3 * size


def bounds(x, y, base, coeff):
    norms = [upper_norm(a, b) for a, b in zip(x, y, strict=True)]
    lower = base * UNIT - 2 * sum(c * b for c, b in zip(coeff, norms, strict=True))
    return dict(norms=norms, minimum_numerator=lower, minimum_radians=lower / UNIT**2)


def certify_matrix(a, b):
    """Verify (a+i b)/UNIT² > 0 by a rounded real factor and exact remainder."""
    h = np.block([[a, -b], [b, a]])
    if h.dtype != np.int64 or not np.array_equal(h, h.T) or abs(h).max() > 4 * UNIT**2:
        raise ValueError("Invalid Hermitian certificate")
    if len(h) > 44:
        raise ValueError("Too many inputs")
    # At most 44 products of entries bounded by 2 UNIT, then 44 row terms.
    c = np.rint(
        np.linalg.cholesky(h.astype(float) - 2e-5 * UNIT**2 * np.eye(len(h)))
    ).astype(np.int64)
    if abs(c).max() > 2 * UNIT:
        raise ValueError("Factor out of bounds")
    r = h - c @ c.T
    if not (2 * r.diagonal() > abs(r).sum(1)).all():
        raise ValueError("Inconclusive rounded factor")


def common_phase(x, y, base, coeff, norms):
    """Hold one ground phase for all twenty delays and every launch."""
    iv = MPIntervalContext()
    iv.dps = 40
    count = 512
    roots = [
        (iv.cos(2 * iv.pi * j / count), iv.sin(2 * iv.pi * j / count))
        for j in range(count)
    ]
    factors = []
    for k in range(1, N):
        angle = iv.pi * k / N
        a = -(N - k) * iv.pi / N**2
        b = -(1 + (N - k) * iv.pi / N * iv.cos(angle) / iv.sin(angle)) / N
        factors.append((a, b))  # conjugate coefficient
    limit = 26273000
    for j in range(count):
        z = np.zeros_like(x[0])
        u, v = z.copy(), z.copy()
        for k, (a, b) in enumerate(factors, 1):
            co, si = roots[j * k % count]
            real, imag = (a * co - b * si) * UNIT, (a * si + b * co) * UNIT
            d, e = round(float(real.mid)), round(float(imag.mid))
            assert (
                abs(real - d) < 1
                and abs(imag - e) < 1
                and max(abs(d), abs(e)) <= 2 * UNIT
            )
            u += d * x[k - 1] - e * y[k - 1]
            v += e * x[k - 1] + d * y[k - 1]
        certify_matrix(
            u + u.T + (base - limit) * UNIT * np.eye(len(u), dtype=np.int64), v - v.T
        )
    # Absorb the allowance on the moment entries and both coefficient components.
    data = 2 * sum(66 * c + 2 * r for c, r in zip(coeff, norms, strict=True))
    second = 2 * sum(
        k * k * c * r for k, (c, r) in enumerate(zip(coeff, norms, strict=True), 1)
    )
    assert data * 100000 < 5 * UNIT**2 and second < 8 * UNIT**2
    # Piecewise linear interpolation over one grid interval, π² < 10.
    assert 8 * 10 * 10000 < 2 * count**2 * 2
    return dict(
        grid_points=count,
        grid_lower=limit / UNIT,
        matrix_allowance=0.00005,
        second_derivative_bound=8,
        interpolation_allowance=0.0002,
        lower_radians=2.627,
    )


def read(mounted=False):
    raw = Path(ports.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    assert (
        data["unit"] == UNIT
        and data["free_beat_sha256"] == sha256(ports.SOURCE.read_bytes()).hexdigest()
    )
    if mounted:
        ports.f.e.m.route(12, True)
        assert ports.f.e.m.source(True)[0]["manifest_sha256"] == data["manifest_sha256"]
    p = np.asarray(data["sweep_ports"])
    assert (
        p.shape == (N - 1, 2, 22, 22)
        and p.dtype.kind == "i"
        and 0 <= p.min() <= p.max() <= UNIT
    )
    x, y = (2 * p - UNIT).transpose(1, 0, 2, 3)
    base, coeff = coefficients()
    results = {
        name: bounds(x[:, i:j, i:j], y[:, i:j, i:j], base, coeff)
        for name, (i, j) in SPAN.items()
    }
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        records_per_sweep=4,
        constant_lower=base,
        modulus_upper=coeff,
        results=results,
        common_ground=common_phase(x, y, base, coeff, results["all"]["norms"]),
        rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
