"""Outward-rounded bounds on the decay of polarization at one port."""
from math import ceil

from mpmath.ctx_iv import MPIntervalContext


def cross(left, right):
    return [left[(i + 1) % 3] * right[(i + 2) % 3] - left[(i + 2) % 3] * right[(i + 1) % 3]
            for i in range(3)]


def rotation(ctx, a, b, s):
    """Rodrigues formula for the registered Q=0 exponential on one triplet."""
    axis = [-ctx.pi / 5 * (s * (x + y) / 4 + s**2 * z / 8)
            for x, y, z in zip(a, b, cross(a, b), strict=True)]
    angle = ctx.sqrt(sum(value**2 for value in axis))
    x, y, z = axis
    h = ctx.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return ctx.eye(3) + ctx.sin(angle) / angle * h + (1 - ctx.cos(angle)) / angle**2 * (h * h)


def contraction_bounds(coords, edges, sector, numerator, shots):
    ctx = MPIntervalContext()
    ctx.dps = 60
    phi = (1 + ctx.sqrt(5)) / 2
    golden = phi if sector == 0 else 1 - phi
    # The carrier lists exact zeros, signed units and signed golden coordinates.
    vectors = [[ctx.mpf(int(v)) if abs(v) in (0, 1) else (golden if v > 0 else -golden)
                for v in xyz] for xyz in coords]
    s = ctx.sqrt(ctx.mpf(numerator) / shots)
    average = ctx.matrix(9)
    for a, b in edges:
        r = rotation(ctx, vectors[a], vectors[b], s)
        for i in range(9):
            for j in range(9):
                average[i, j] += r[i // 3, j // 3] * r[i % 3, j % 3] / len(edges)
    # J maps X to tr(X) I/3. These rotations give AJ = JA = J.
    for i in (0, 4, 8):
        for j in (0, 4, 8):
            average[i, j] -= ctx.mpf(1) / 3
    bounds = {}
    for n in (16, 64, 256, 1024):
        power = average**n
        norm = ctx.sqrt(sum(value**2 for value in power))
        scale = 10**9
        upper = ceil(float(norm.b) * scale) + 1
        if not norm.b <= ctx.mpf(upper) / scale:
            raise ArithmeticError("decimal upper bound failed its interval check")
        bounds[str(n)] = upper / scale
    return bounds
