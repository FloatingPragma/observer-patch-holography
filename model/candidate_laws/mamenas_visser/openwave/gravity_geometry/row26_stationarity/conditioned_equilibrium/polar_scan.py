"""Physical polarization and independently heralded comparison signs on the same clock."""

from fractions import Fraction as F
import hashlib
from itertools import product
import json

import numpy as np

from scan import (
    FACES,
    HERE,
    MATCH,
    PAIR,
    coordinates,
    curvature,
    orbit_geometry,
)

POLAR = (F(0), F(1, 3), F(1, 2), F(3, 5))


def model(t, k):
    same = (1 + 2 * t * t) / 3
    crossing = (1 - t * t) / 3
    self_sign = (1 - same) / 2
    opp = 1 / (1 - self_sign**2)
    lens = [opp / (1 - ov) for ov in (same, crossing)]
    gain = [(s - opp) / 2 for s in lens]
    center = [opp + g for g in gain]
    opportunity = F(8, 27) ** k
    eq = 1 - opportunity / 3
    ne = 1 - opportunity / 2
    rho = (eq - ne) / (eq + ne)
    prob = ((eq + ne) / 2) ** 6
    return tuple(center), tuple(gain), rho, prob


def convex_gap(p):
    a, b, c = (p[FACES[:, j]] for j in range(3))
    w = np.cross(b - a, c - a)
    gaps = []
    for fi, ids in enumerate(FACES):
        gaps.extend((a[fi] - np.delete(p, ids, axis=0)) @ w[fi])
    return min(gaps)


def frame(t, k):
    center, gain, rho, prob = model(t, k)
    uc, vc = map(float, center)
    g, h = map(float, gain)
    rho = float(rho)
    u = uc + g * rho
    v = vc
    row = {
        "t": str(t),
        "k": k,
        "rho": rho,
        "pass_probability": float(prob),
        "center": [uc, vc],
        "gain": [g, h],
        "u": u,
        "v": v,
    }
    if 2 * v * v <= 3 * (u / 2) ** 2:
        return row | {"status": "exterior"}
    pts = coordinates(u, v)
    gap = convex_gap(pts)
    if gap < 1e-10:
        return row | {"status": "nonconvex", "convex_gap": gap}
    A, V, Au, Av, Vu, Vv = orbit_geometry(u, v)
    lag = np.arctanh(rho)
    slope = Au - Av * Vu / Vv
    eta = 6 * lag / (g * slope)
    mu = eta * Av / Vv
    signs = np.where(MATCH, lag, 0)
    weights = np.prod(1 + rho * PAIR[:, MATCH], axis=1) / 4096
    m = rho * MATCH
    cov = PAIR.T @ (weights[:, None] * PAIR) - m[:, None] * m
    eig = curvature(pts, cov, signs, eta, mu, np.where(MATCH, g, h))
    return row | {
        "status": "positive_maximum"
        if eta > 0 and eig[-1] < -1e-7
        else "positive_saddle"
        if eta > 0
        else "nonpositive_price",
        "eigen_min": eig[0],
        "eigen_max": eig[-1],
        "price": eta,
        "mu": mu,
        "A": A,
        "V": V,
        "convex_gap": gap,
        "area_slope": slope,
        "dS_per_u": -6 * lag / g,
    }


def main():
    rows = [frame(t, k) for t, k in product(POLAR, range(5))]
    print(
        [(r["t"], r["k"], r["status"], round(r.get("eigen_max", 0), 5)) for r in rows]
    )
    accepted = [r for r in rows if r["status"] == "positive_maximum"]
    print("CHOSEN", accepted[:1])
    (HERE / "polar-grid.json").write_text(
        json.dumps(
            {
                "design_sha256": hashlib.sha256(
                    (HERE / "POLARIZED.md").read_bytes()
                ).hexdigest(),
                "rows": rows,
                "selected": accepted[0] if accepted else None,
            },
            sort_keys=True,
            separators=(",", ":"),
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
