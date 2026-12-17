"""Check integer primal and Farkas witnesses with Arb on the 98 v5 field pairs."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from flint import arb, ctx

from .. import compare
from ..forecast import issue
from ..propagation import balls

HERE = Path(__file__).resolve().parent
AUDITS = ("inside", "outside", "same_total", "inside_R4", "seventh")
RADII = (*issue.RADII, F(13, 5))
TICK = 10**6
SCALE = 10**12


def settings():
    return list(product(balls.HOMES, balls.CHARGES, (1, 0), range(1, balls.STOPS + 1)))


def zero(key):
    _, j, _, n = key
    return j == 0 or (j == 3 and n == 1)


def knots(s):
    """Mass times pi at the preceding squared radii, starting at zero."""
    x = y = m = arb(0)
    result = []
    for r, a in zip(RADII, s, strict=True):
        u = balls.ball(r * r)
        v = balls.ball(r) * a
        k = (v - y) / (u - x)
        result.append(k - m)
        x, y, m = u, v, k
    return result


def reconstruct(weights):
    anchors = (0, *RADII[:-1])
    return [
        sum(
            balls.ball(max(F(0), r * r - t * t)) * w
            for t, w in zip(anchors, weights, strict=True)
        )
        / balls.ball(r)
        for r in RADII
    ]


def fixed(x):
    a = round(float(x) * SCALE)
    assert abs(x * SCALE - a) < 1
    return a


def tickets(terms):
    alpha = {}
    for h, j, w, t, n in terms:
        key = (h, j, w, t)
        assert n > 0 and isinstance(n, int) and key not in alpha and not zero(key)
        alpha[key] = n
    assert set(alpha) <= set(settings()) and sum(alpha.values()) == TICK
    return alpha


def dual(name, cert):
    # Expand y.G + z.B as one row multiplier per context and measured knot.
    n = 7 if name == "seventh" else 6
    y = [[0] * n for _ in range(98)]
    for i, t in cert["y"]:
        assert isinstance(t, int) and t > 0 and 0 <= i < 98 * n and not y[i // n][i % n]
        y[i // n][i % n] = t
    mass = sum(map(sum, y))
    z = cert["z"]
    assert all(isinstance(t, int) for t in z)
    if name == "same_total":
        assert len(z) == 97
        for i, t in enumerate(z, 1):
            for k in range(6):
                y[i][k] += t
                y[0][k] -= t
    elif name == "inside_R4":
        assert len(z) == 98
        for i, t in enumerate(z):
            y[i][5] += t
    else:
        assert name in ("inside", "outside", "seventh") and not z
    return y, mass, sum(map(abs, z))


def readings(design, words, pair, masks):
    a, b, d = pair
    p = arb(d - 1) / (2 * d - 1)
    for h, j in product(balls.HOMES, balls.CHARGES):
        path = balls.response.topology(design, h)
        left = balls.positions(path, j, words[a])
        right = balls.positions(path, j, words[b])
        for n, (l, r) in enumerate(zip(left, right, strict=True), 1):
            if zero((h, j, 1, n)):
                assert all((x - y).contains(0) for x, y in zip(l, r, strict=True))
                continue
            s = balls.entropy(p, l, r, masks)
            for side in (1, 0):
                yield (h, j, side, n), s["in" if side else "out"]


def incidence(design):
    masks = balls.selectors(design["sites"])
    for side, subsets in masks.items():
        for r in RADII[4:]:
            cut = compare.sites_at(r)
            subsets.append(
                [
                    i
                    for i, t in enumerate(design["sites"])
                    if (t in cut) == (side == "in")
                ]
            )
    assert set(masks["in"][-1]) - set(masks["in"][-2]) == {design["sites"].index(1112)}
    return masks


def check():
    assert __debug__ and ctx.prec == balls.response.PREC
    reg, words, rows, digests = compare.sharp.replay()
    pairs, _, _ = compare.sharp.holding(words, rows)
    data = (HERE / "certificate.json").read_bytes()
    cert = json.loads(data)
    outer = (HERE / "outer.json").read_bytes()
    extra = json.loads(outer)
    assert extra["k"] == 7
    cert["seventh"] = extra["proof"]
    alpha = tickets(cert["mixed"])
    design = balls.response.tree(reg)
    masks = incidence(design)
    active = [t for t in settings() if not zero(t)]
    assert len(active) == 508 and len(settings()) == 640
    ds = {name: dual(name, cert[name]) for name in AUDITS}
    dots = {
        name: {
            t: arb(0)
            for t in active
            if name not in ("inside", "outside") or t[2] == int(name == "inside")
        }
        for name in AUDITS
    }
    norms = dict.fromkeys(active, arb(0))
    checks = []
    first_six = []
    for i, pair in enumerate(pairs):
        pooled = [arb(0)] * 7
        seen = set()
        for key, s in readings(design, words, pair, masks):
            assert key not in seen
            seen.add(key)
            mu = knots(s)
            for v in mu:
                norms[key] = max(norms[key], abs(v))
            if key in alpha:
                for k, q in enumerate(s):
                    pooled[k] += alpha[key] * q
            for name, w in dots.items():
                if key in w:
                    y = ds[name][0][i]
                    w[key] += sum(
                        c * t for c, t in zip(y, mu[: len(y)], strict=True) if c
                    )
        assert seen == set(active)
        pooled = [s / TICK for s in pooled]
        mm = knots(pooled)
        assert all(q > arb("0.000354") for q in mm[:6])
        first_six.extend(mm[:6])
        assert mm[6] > 0 or mm[6] < 0
        assert all(
            (a - b).contains(0) for a, b in zip(pooled, reconstruct(mm), strict=True)
        )
        checks.append(
            {
                "pair": pair,
                "responses_e12": [fixed(q) for q in pooled],
                "increments_e12": [fixed(q) for q in mm],
            }
        )
    proofs = {}
    for name, cols in dots.items():
        _, mass, eq = ds[name]
        assert all(z < 0 for z in cols.values())
        bounds = {key: -d / mass for key, d in cols.items()}
        assert all(n > 0 for n in norms.values())
        # One stable lower bound from the certified maximum over each column.
        weakest = min(bounds, key=lambda k: float(bounds[k]))
        assert all(d > arb("1e-10") for d in bounds.values())
        proofs[name] = {
            "checked": len(cols),
            "sum_y": mass,
            "sum_abs_z": eq,
            "weakest": weakest,
            "strict_separation_e12": fixed(bounds[weakest]),
        }
    return {
        "inputs": digests,
        "certificate_sha256": sha256(data).hexdigest(),
        "outer_sha256": sha256(outer).hexdigest(),
        "arb_bits": ctx.prec,
        "zero_columns": len(settings()) - len(active),
        "ticket_counts": {
            "settings": len(alpha),
            "units": TICK,
            "inside": sum(w for k, w in alpha.items() if k[2]),
            "sender1113": sum(w for k, w in alpha.items() if k[0] == 1113),
            "positive_charge_contrast": sum(w for k, w in alpha.items() if k[1] > 0),
        },
        "radii": list(map(str, RADII)),
        "cuts": [compare.sites_at(r) for r in RADII],
        "separation": proofs,
        "min_increment_e12": fixed(min(first_six, key=float)),
        "passes_seventh": sum(row["increments_e12"][6] > 0 for row in checks),
        "rows": checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with ctx.workprec(balls.response.PREC):
        out = check()
    payload = json.dumps(out, separators=(",", ":"), sort_keys=True) + "\n"
    target = HERE / "verified.json"
    if args.write:
        target.write_text(payload)
    else:
        assert payload == target.read_text()
    print({k: v for k, v in out.items() if k not in ("rows", "cuts")})
    print(next(r for r in out["rows"] if r["pair"][1] == 340))


if __name__ == "__main__":
    main()
