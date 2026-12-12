"""Integer triangular sectors. A remote Dirichlet ring regulates the cone."""

from math import pi, sqrt
import numpy as np
from scipy.linalg import eigh

from ..boundary import HEIGHT, KAPPA, TAGS

ROOT = sqrt(3)
DIRECTIONS = np.array(((-1, 1), (0, 1), (1, 0), (1, -1), (0, -1), (-1, 0)))
BASIS = np.array(((-0.5, HEIGHT), (0.5, HEIGHT)))
BEARINGS = DIRECTIONS @ BASIS
VERTICES = (BEARINGS + np.roll(BEARINGS, -1, axis=0)) / 3
DEPTHS = (2, 4, 6, 8, 10, 12)


def compare(single, double, radius):
    """Six-site release and independent gradient response for radial unit vector."""
    R = np.linalg.norm(radius)
    n = radius / R
    direction = VERTICES.T
    answer = {}
    for q in TAGS:
        factor = -q * q / (4 * KAPPA)
        f = np.exp(factor * single)
        # Zero-sum centroid. Subtract the common first value for stability.
        contrast = np.exp(factor * double)
        force = direction @ (contrast - contrast[0]) / 12
        accel = -force @ n
        side = force @ np.array([-n[1], n[0]])
        recoil = np.sum((BEARINGS @ np.array([-n[1], n[0]])) ** 2 * f) / 18
        answer[str(q)] = dict(
            inward=accel, transverse=side, mobility=recoil, scaled_inward=accel * R**2
        )
    return answer


def sector_matrix(fan, wall, wave):
    """Project onto a rotational character and provide its face coordinates."""
    index = {(r - v, v): r * (r - 1) // 2 + v for r in range(1, wall) for v in range(r)}
    root = len(index)
    size = root + int(wave == 0)
    A = 6 * np.eye(size, dtype=complex)
    phase = np.exp(2j * pi * wave / fan)

    def row(p):
        u, v = p
        if u == v == 0:
            if wave:
                return 0, 0
            return root, ROOT * sqrt(2)  # sqrt(fan) / sqrt(fan/6)
        if u == 0:
            return index[v, 0], phase
        return index[u, v], 1

    for r in range(wall):
        for v in range(r + 1):
            u = r - v
            i, z = row((u, v))
            for du, dv in ((1, 0), (0, 1), (-1, 1)):
                if (u == 0 and du != 1) or r + du + dv >= wall:
                    continue
                j, w = row((u + du, v + dv))
                A[i, j] -= np.conj(z) * w
                A[j, i] -= np.conj(w) * z

    return (A.real if wave == 0 else A), row


def sector(fan, wall, wave, addresses):
    A, row = sector_matrix(fan, wall, wave)
    lam, B = eigh(A)
    assert 0 < lam[0] and lam[-1] < 9 + 1e-10
    weight = 1 / (lam**1.5 * np.sqrt(1 - lam / 36))

    def values(point):
        i, z = row(point)
        return B[i] * z

    costs = []
    for x in addresses:
        diff = values(x) - np.array([values(x + y) for y in DIRECTIONS])
        both = diff + np.roll(diff, -1, axis=0)
        costs.append(np.abs(np.array([diff, both])) ** 2 @ weight)
    return np.array(costs) / fan


def costs(fan, wall, addresses):
    return sum(
        (1 if j == 0 or 2 * j == fan else 2) * sector(fan, wall, j, addresses)
        for j in range(fan // 2 + 1)
    )


def read(fan, wall):
    addresses = np.array([(n // 2, n // 2) for n in DEPTHS])
    total = costs(fan, wall, addresses)
    return [
        dict(
            depth=n,
            range=n * HEIGHT,
            tags=compare(one, two, np.array([0.0, n * HEIGHT])),
        )
        for (one, two), n in zip(total, DEPTHS, strict=True)
    ]
