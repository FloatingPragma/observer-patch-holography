"""Finite angular response controls for a hypothetical unit de Sitter blank."""

from math import acosh, acos, asinh, atanh, cosh, floor, pi, sinh, sqrt, tanh
from pathlib import Path
import json
import numpy as np

from ...cell import port_service

OUT = Path(__file__).with_suffix(".json")
S = np.sqrt((1 + np.array([-1 / sqrt(5), 1 / sqrt(5), 1])) / 2)


def bearings():
    t = np.asarray(port_service())[:, :3, :3]
    pilots = np.einsum("iab,jba->ij", t, t - t.conj()).real / 2
    table = pilots @ pilots.T
    want = np.repeat([1, 1 / sqrt(5), -1 / sqrt(5), -1], [1, 5, 5, 1])
    assert np.max(abs(np.sort(table)[:, ::-1] - want)) < 1e-12
    return [1, 5, 5, 1]


def blank(r):
    q = sqrt(1 - r * r)
    times = np.array([2 * q * asinh(s * r / q) for s in S])

    def ratio(a):
        return (a[1] - a[0]) / (a[2] - a[0])

    gap = ratio(times) - ratio(S)
    return dict(
        radius=r,
        half_echo=[round(float(x), 12) for x in times],
        clock_ratio=round(float(ratio(times)), 12),
        flat_ratio=round(float(ratio(S)), 12),
        first_integer_span_over_threshold=floor(2 / gap) + 1,
    )


def replay(order=80):
    """Keep both incidence and travel time by two corrections per turning interval."""
    r = 0.5
    a = atanh(r)
    b0 = sinh(a) * np.sqrt((1 - S[1::-1] ** 2) / (1 + sinh(a) ** 2 * S[1::-1] ** 2))
    x1, x2 = np.arcsinh(b0)
    nodes, weights = np.polynomial.legendre.leggauss(order)
    eps = 1e-7
    b = b0 * (1 + eps)

    def bump(c, width, end=False):
        z = (nodes - 1) / 2 if end else nodes
        return (
            c + width * z,
            weights * width / (2 if end else 1),
            np.exp(1 - 1 / (1 - z * z)),
        )

    terms = [
        bump(left + p * (right - left), 0.11 * (right - left))
        for left, right in [(x1, x2), (x2, a)]
        for p in (0.25, 0.62)
    ]
    terms.append(bump(a, 0.15 * (a - x2), True))

    def initial(x):
        return np.array(
            [acosh(cosh(a) / sqrt(1 + x * x)), acos(x / tanh(a) / sqrt(1 + x * x))]
        )

    def rays(coeff):
        residual = np.array(
            [initial(z) - initial(t) for z, t in zip(b, b0, strict=True)]
        )
        jac = np.zeros((2, 2, 4))
        volume = 0.0
        for j, (x, w, bump_j) in enumerate(terms):
            base = np.sinh(x)
            df = sinh(a) * bump_j * (coeff[j] if j < 4 else eps * (1 + x - a))
            f = base + df
            volume += w @ (df * (2 * base + df) / np.cosh(x) ** 3)
            for k, t in enumerate(b):
                if j < 2 * k:
                    assert max(f) < t
                    continue
                assert min(base) > t and min(f) > t

                def rates(y):
                    return np.array([y, t / y]) / np.sqrt(y * y - t * t)

                residual[k] += (rates(f) - rates(base)) @ w
                if j < 4:
                    kernel = -t * t * sinh(a) * bump_j / (f * f - t * t) ** 1.5
                    jac[k, :, j] = np.array([kernel, kernel * (2 / t - t / f**2)]) @ w
        return residual.ravel(), jac.reshape(4, 4), volume

    coeff = np.zeros(4)
    for _ in range(4):
        y, jac, _ = rays(coeff)
        coeff -= np.linalg.solve(jac, y)
    y, jac, volume = rays(coeff)
    x, w, h = bump(x1 / 2, x1 / 4)
    z = sinh(a) * h
    linear = w @ (2 * z * np.sinh(x) / np.cosh(x) ** 3)
    quad = w @ (z**2 / np.cosh(x) ** 3)
    inner = -2 * volume / (linear + sqrt(linear**2 - 4 * quad * volume))
    return dict(
        max_half_error=float(max(abs(y))),
        inner_coefficient=float(inner),
        volume_error=4 * pi * float(abs(volume + inner * (linear + quad * inner))),
        area_factor=(1 + eps) ** 2,
        jacobian_det=float(np.linalg.det(jac)),
        coefficients=list(coeff),
    )


def report():
    data = replay()
    assert data["max_half_error"] < 1e-12 and data["volume_error"] < 1e-12
    return dict(
        pilot_multiplicities=bearings(),
        blank=[blank(r) for r in (0.25, 0.375, 0.5)],
        scope="Pilot angles only. Conditional geometry, no physical timing data.",
        control=dict(
            area_factor=data["area_factor"],
            numerical_residual_below=1e-12,
            inner_coefficient=round(data["inner_coefficient"], 10),
            coefficients=[round(float(z), 10) for z in data["coefficients"]],
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
