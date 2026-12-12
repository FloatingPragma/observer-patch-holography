"""Hold the cold packet and distance fixed while changing the optical defect."""

import numpy as np
from scipy.linalg import eigh
from ..boundary import HEIGHT, KAPPA
from ..cone.lattice import sector_matrix
from .band import cold


def compare(s, pos, ruler, wall=20):
    R = 6 * HEIGHT
    psi = cold(pos, 0, R, 2.25)
    owner = np.flatnonzero(psi)
    a, b = np.asarray([(i, j) for i in owner for j in s.g[i]]).T

    def address(f):
        x, d = s.tri[f]
        return (d - x) // 2, (d + x) // 2

    pairs = [
        tuple(map(address, sorted(s.faces[i] & s.faces[j])))
        for i, j in zip(a, b, strict=True)
    ]
    assert all(len(pair) == 2 for pair in pairs)

    def fan(k):
        total = 0.0
        K = np.zeros(len(pairs))
        for j in range(k // 2 + 1):
            M, loc = sector_matrix(k, wall, j)
            lam, U = eigh(M)
            mult = 1 if j == 0 or 2 * j == k else 2
            omega = np.sqrt(lam * (1 - lam / 36))
            total += mult * omega.sum() / 2

            def row(p):
                index, coefficient = loc(p)
                return coefficient * U[index]

            diff = np.array([row(x) - row(y) for x, y in pairs])
            K += mult / k * (abs(diff) ** 2 @ (1 / (omega * lam)))
        result = {}
        for q in (0, 1, -3):
            amp = psi[a] * np.exp(-q * q * K / (4 * KAPPA)) / 2
            count = np.bincount(b, weights=amp, minlength=len(psi))
            weighted = np.bincount(
                b, weights=amp * (ruler[a] - ruler[b]), minlength=len(psi)
            )
            result[str(q)] = 2 * count @ weighted
        return total, result

    rows = [fan(k) for k in (4, 5, 6)]
    mass = [rows[i][0] - (4 + i) * rows[2][0] / 6 for i in (0, 1)]
    compare = {}
    for q in ("1", "-3"):
        accel = [d[q] for _, d in rows]
        ratio = (accel[0] - accel[2]) / (accel[1] - accel[2])
        compare[q] = dict(inward=accel, ratio=ratio)
    assert all(abs(d["0"]) < 1.0e-13 for _, d in rows)
    return dict(
        wall=wall,
        depth=6,
        width=2.25,
        mass=mass,
        energy_ratio=mass[0] / mass[1],
        motion=compare,
    )
