"""What calibrated directional readings would suffice at the 1113 chart centre?"""

import json
from itertools import combinations
from math import log, sqrt
from pathlib import Path

import numpy as np
from flint import fmpq as Q
from flint import fmpq_mat as Mat
from flint import fmpz_mat

from ....band import orientation as o
from ....cycle import panel
from ...join import placement as z

HERE = Path(__file__).resolve().parent
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "aab521670b633c0851993095345e3dff55095e0c43461ceff577d13b4730a5be"
COUNTS = "6f1ce4023886fb3fdf8e0f4b7abd6bb7961ad7e2ed744fe35b0344e0d5b2a43d"
CENTRE = 1113
TRANSVERSE = (1118, 796, 1119, 1107, 1105, 1104)
OPTICAL = (1119, 1115, 785, 787, 1112, 1105, 1104, 1117, 1114)


def rays():
    rec = panel.read(HERE.parents[1] / "join/proof.json", JOIN)
    assert rec["manifest"] == PIN
    panel.read(HERE.parents[4] / "cloud/receipts/level202-r13952/manifest.json", PIN)
    order = rec["order"]
    assert order["denominator"] == z.UNIT and tuple(order["keys"]) == z.KEYS
    assert tuple(map(tuple, order["coordinates"])) == z.ROWS
    homes = {k - panel.BASE: a[:3] for k, a in zip(z.KEYS, z.ROWS, strict=True)}
    c = homes.pop(CENTRE)
    offsets = {
        k: tuple(x - y for x, y in zip(a, c, strict=True)) for k, a in homes.items()
    }
    return dict(sorted(offsets.items(), key=lambda item: squared(item[1])))


def squared(p):
    return sum(x * x for x in p)


def row(p, optical):
    x, y, t = p
    a = [x * x, y * y, t * t, x * y, x * t, y * t]
    if optical:
        return [x * z.UNIT, y * z.UNIT, t * z.UNIT, *a], z.UNIT**2
    return a, squared(p)


def frame(sites, chosen, optical):
    """Exact linear design, minimum cardinality and minimum worst-case gain."""
    d = len(chosen)
    assert d == (9 if optical else 6)
    c = [0] * (d - 6) + [1, 1, 1, 0, 0, 0]
    rows = {k: row(v, optical) for k, v in sites.items()}
    checks = 0
    for subset in combinations(rows.values(), d - 1):
        assert fmpz_mat([a for a, b in subset] + [c]).det() != 0
        checks += 1
    M = {k: [Q(e, b) for e in a] for k, (a, b) in rows.items()}
    local = [k for k, p in sites.items() if squared(p) < 25 * z.UNIT**2]
    assert len(local) == 14 and set(chosen) <= set(local)
    A = Mat([M[k] for k in chosen])
    inv = A.inv()
    objective = Mat([[Q(e, 3) for e in c]])
    w = objective * inv
    signs = Mat([[1 if e > 0 else -1] for e in w.entries()])
    witness = inv * signs
    gain = sum(map(abs, w.entries()))
    caps = [abs((Mat([M[k]]) * witness)[0, 0]) for k in local]
    assert w * A == objective and max(caps) == 1 and (objective * witness)[0, 0] == gain
    # Each row gives an independent directional reading on the same polynomial.
    held = [k for k in local if k not in chosen]
    readout = Mat([M[k] for k in held]) * inv
    assert readout * A == Mat([M[k] for k in held])
    nearest = Mat([M[k] for k in local[:d]])
    return {
        "sensors": list(chosen),
        "held": held,
        "smaller_supports_tested": checks,
        "weights": [round(float(e), 10) for e in w.entries()],
        "equal_error_gain": round(float(gain), 10),
        "nearest_gain": round(
            float(sum(map(abs, (objective * nearest.inv()).entries()))), 10
        ),
        "max_abs_dual_local": float(max(caps)),
        "max_held_gain": round(
            float(max(sum(map(abs, r)) for r in readout.tolist())), 10
        ),
        "largest_radius": round(
            sqrt(max(squared(sites[k]) for k in chosen)) / z.UNIT, 9
        ),
    }, inv


def booked():
    """Test a quartic contraction on *other* blade settings in the Level 10 archive."""
    record = panel.read(HERE.parents[2] / "band/counts.json", COUNTS)["level10"]
    manifest = record["manifest_sha256"]
    panel.read(HERE.parents[4] / "cloud/receipts/level10/manifest.json", manifest)
    table, _, pin = o.calibration()
    results = []
    for chart, r in zip((30, 31), np.array(record["counts"]), strict=True):
        u = table[chart]
        x = o.signed(u[:, :, 1]) / o.GAIN
        gram = x @ x.T
        assert np.max(abs(np.diag(gram) - 1)) < 1e-11
        assert (
            np.max(
                abs(
                    np.sort(gram, axis=1)
                    - np.r_[-1, np.full(5, -1 / sqrt(5)), np.full(5, 1 / sqrt(5)), 1]
                )
            )
            < 1e-11
        )
        # No fitted changes of axes, gains or chart from the held counts.
        a, b, c = x.T
        f = np.column_stack(
            [(b * b - a * a) / 2, (c * c - b * b) / 2, -a * b, -a * c, -b * c]
        )
        assert np.max(abs((f * f).mean(axis=0) - 1 / 15)) < 1e-12
        assert (
            np.max(abs((u[1:25:2, :, 1] - u[2:25:2, :, 1])[:, o.REAL] - o.GAIN * f))
            < 1e-12
        )
        n = r[1:25, :, 0][:, o.REAL].reshape(12, 2, 5)
        k = r[1:25, :, 2][:, o.REAL].reshape(12, 2, 5)
        weights = f[:, None, :] * np.array([1, -1])[None, :, None] / (60 * o.GAIN)
        estimate = float((weights * k / n).sum())
        width = sqrt(float((weights**2 / n).sum()) * log(400) / 2)
        assert 0 < estimate - width < 1 / 15 < estimate + width
        results.append(
            {
                "chart": chart,
                "observations": int(n.sum()),
                "minimum": int(n.min()),
                "estimate": round(estimate, 9),
                "half_width": round(width + 1e-8, 9),
            }
        )
    return {
        "level10_manifest": manifest,
        "counts": COUNTS,
        "analyzer": pin,
        "quartic_target": "1/15",
        "conditional_family_risk": 0.01,
        "observed": results,
    }


def moments(theta, a=1):
    """Coefficients of angular means of lapse squared and cubed on optical spheres."""
    x, y, z, u, v, w, xy, xz, yz = theta
    H = Mat(
        [
            [u, xy * Q(1, 2), xz * Q(1, 2)],
            [xy * Q(1, 2), v, yz * Q(1, 2)],
            [xz * Q(1, 2), yz * Q(1, 2), w],
        ]
    )
    b = Mat([[x, y, z]])
    t = u + v + w
    t2 = sum((H * H)[i, i] for i in range(3))
    t3 = sum((H * H * H)[i, i] for i in range(3))
    q = t / 3
    b2 = (b * b.transpose())[0, 0]
    C = (t * t + 2 * t2) / 15
    D = (b2 * t + 2 * (b * H * b.transpose())[0, 0]) / 15
    E = (t * t * t + 6 * t * t2 + 8 * t3) / 105
    return [Q(a) ** 2, 2 * a * q + b2 / 3, C], [
        Q(a) ** 3,
        3 * a**2 * q + a * b2,
        3 * (a * C + D),
        E,
    ]


def unit_ball(theta, inv, residual, noise):
    """Enclose optical spheres at V=4*pi/3. Error inputs are in normalized lapse."""
    R = 2
    gain = sum(
        sum(map(abs, t)) * (R if i < 3 else R**2) for i, t in enumerate(inv.tolist())
    )
    bound = residual + gain * (noise + residual)
    assert (
        0
        <= bound
        < 1 - sum(abs(t) * (R if i < 3 else R**2) for i, t in enumerate(theta))
    )
    small, low = moments(theta, 1 - bound)
    large, high = moments(theta, 1 + bound)

    def locate(v):
        def value(r):
            return sum(t * r ** (2 * j + 3) / (2 * j + 3) for j, t in enumerate(v))

        a, b = Q(0), Q(R)
        assert value(a) < Q(1, 3) < value(b)
        for _ in range(50):
            m = (a + b) / 2
            if value(m) > Q(1, 3):
                b = m
            else:
                a = m
        return a, b

    l = locate(high)[0]
    r = locate(low)[1]
    assert 0 < l <= r < R
    lower = sum(
        min(t * l ** (2 * j + 2), t * r ** (2 * j + 2)) for j, t in enumerate(small)
    )
    upper = sum(
        max(t * l ** (2 * j + 2), t * r ** (2 * j + 2)) for j, t in enumerate(large)
    )

    def endpoints(a, b):
        U = 10**10
        return [int((a * U).floor()) / U, int((b * U).ceil()) / U]

    return {
        "residual": str(residual),
        "noise": str(noise),
        "uniform_lapse_error_ceiling": endpoints(Q(0), bound)[1],
        "optical_radius": endpoints(l, r),
        "area_over_4pi": endpoints(lower, upper),
    }


def run():
    sites = rays()
    tr, _ = frame(sites, TRANSVERSE, False)
    clocks, inv = frame(sites, OPTICAL, True)
    # An anisotropic, positive test timing function, not recorded times.
    theta = [Q(i, 1000) for i in [7, -1, 2, -2, -1, -3, 1, 2, -1]]
    signals = []
    for k in OPTICAL:
        a, b = row(sites[k], True)
        signals.append([sum(e * t for e, t in zip(a, theta, strict=True)) / b])
    fitted = (inv * Mat(signals)).entries()
    assert fitted == theta
    A, V = moments(fitted)
    return {
        "level202_manifest": PIN,
        "chart": JOIN,
        "centre": CENTRE,
        "occupied_radii": [
            [k, round(sqrt(squared(sites[k])) / z.UNIT, 10)] for k in list(sites)[:2]
        ],
        "local_count": 14,
        "noncentral_count": len(sites),
        "transverse_design": tr,
        "optical_design": clocks,
        "synthetic_lapse_check_only": {
            "coefficients": list(map(str, theta)),
            "unit_volume_radius_case": unit_ball(fitted, inv, Q(1, 10**7), Q(1, 10**7)),
            "mean_square": list(map(str, A)),
            "mean_cube": list(map(str, V)),
            "fixed_volume_leading": str(A[1] - V[1] * Q(2, 5)),
        },
        "booked_signs": booked(),
    }


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(run(), indent=2) + "\n")
