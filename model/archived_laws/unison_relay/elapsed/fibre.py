"""Reanalyse the measured returns for a phase, a possible radius and a wall rate."""

import json
from flint import arb, acb, acb_mat, ctx
from ...unison_reply import front, packet
from ..watch import patch
from ..watch.ratio import bounds
from . import runs, inverse as inv, alternatives as alt, harmonics


def triplet(u):
    return acb_mat([[u[i, j] for j in range(3)] for i in range(3)])


def angle(info, tape, path):
    """Lift the opening phase using the recorded offer and the short link drift."""
    mesh = front.field.layout(info)
    keys = {tuple(p): j for j, p in enumerate(mesh.pair)}
    lo, hi = tape["lo"][0], tape["hi"][0]
    first = inv.gates(mesh, lo, hi)
    flux = front._gains(mesh, front._words(info)[:2], tape["lab"])[0]
    second = inv.next_links(mesh, first, flux)
    total = arb(0)
    for write, a, b in path:
        e = keys[min(a, b), max(a, b)]
        z = (arb(float(lo[e])) - arb(float(hi[e]))) / arb(12).sqrt()
        if write == 2:
            drift = triplet(second[e]).det() / triplet(first[e]).det()
            theta = drift.arg()
            if not abs(theta) < 1:
                raise ValueError("drift lift")
            z += theta
        total += z if a < b else -z
    return total / 6


def recover(setup, alpha, measured):
    """Principal gap from the modulus and phase. Retain every duration branch."""
    terms, _ = setup
    residual = abs(terms[1][0]) + abs(terms[2][0])
    if not residual < arb("1e-20"):
        raise ValueError("not axial")
    # Fold the free central translation out of the original transport.
    neutral = [terms[k][0] * acb(0, 5 * alpha).exp() for k in (0, 3)]
    eps = acb(arb(0, residual), arb(0, residual))
    todo = [(0, 0)]
    groups = []
    last = -2
    while todo:
        i, depth = todo.pop()
        w = arb(21) / (5 << depth)
        s = (i + arb(1) / 2) * w + arb(0, w / 2)
        z = (
            sum(
                c * (terms[k][1] * s).exp()
                for c, k in zip(neutral, (0, 3), strict=True)
            )
            + eps
        )
        if not abs(z).overlaps(abs(measured)):
            continue
        if depth < 18:
            todo.extend(((2 * i + 1, depth + 1), (2 * i, depth + 1)))
            continue
        phase = (measured / z).arg()
        if not abs(phase) < arb.pi():
            raise ValueError("split principal arc")
        if i != last + 1:
            groups.append([])
        groups[-1].append((bounds(s), bounds(-phase / alpha)))
        last = i
    if not groups:
        raise ValueError("lost nominal gap")
    return [
        dict(total=inv.hull([s for s, g in group]), gap=inv.hull([g for s, g in group]))
        for group in groups
    ]


def cover():
    saved = alt.data()
    rows = {}
    for seed, a, b, arm in runs.panel():
        info, t, _ = arm
        key = str(seed)
        r = saved[key]
        setup, path = inv.factors(arm, a, b)
        if [list(x) for x in path] != r["path"]:
            raise ValueError("changed route")
        tape = {k: t[k][:2] for k in ("lab", "lo", "hi")}
        alpha = angle(info, tape, path)
        direct = harmonics.predict(
            front.field.layout(info), front._words(info)[:2], tape
        )[a]
        if (
            not abs(alpha - direct["alpha"]) < arb("1e-11")
            or not 0 < abs(alpha) < arb.pi()
        ):
            raise ValueError("phase lift")
        tau = arb(r["result"]["total"][0])
        room = (4 - tau**2).sqrt()
        row = dict(
            origin=a,
            mid=b,
            lower=float(tau),
            alpha=bounds(alpha),
            vertical_upper=bounds(room)[1],
            radius_upper=bounds(room / abs(alpha))[1],
        )
        if "strips" in r["result"]:
            row["principal"] = recover(setup, alpha, inv.measurement(r["training"])[0])
            row["alias_period"] = bounds(2 * arb.pi() / abs(alpha))
        rows[key] = row
    return rows


def station(rows):
    calibration, faces, seams, g = patch.read()
    patch.check(g, faces, seams)
    if faces[4] != [0, 10, 11] or faces[15] != [4, 9, 5]:
        raise ValueError("home assignment")
    # Check exactly the same pair of Gram blocks as the 11 and 8 calculation.
    # The caller already checked the real 11,8. Reusing their inequality
    # requires an independent check of the 4,15 blocks on the actual chart.
    c = 1 / arb(5).sqrt()
    tol = arb("1e-12")
    for first, second, block in [
        (f, f, [[1 if i == j else c for j in range(3)] for i in range(3)])
        for f in (4, 15)
    ] + [(4, 15, [[-c, -c, c], [-c, -1, -c], [c, -c, c]])]:
        for i, a in enumerate(faces[first]):
            for j, b in enumerate(faces[second]):
                for v in (g[a, b], g[b, a]):
                    if not abs(arb(float(v)) - block[i][j]) < tol:
                        raise ValueError("patch shapes")
    separation = arb(patch.geometry()["gram_tolerance_1e_12"]["separation_degrees"][0])

    # Interval enclosures of the radar angles, including Gram uncertainty.
    def radar(a, b):
        def dot(x, y):
            return sum(arb(float(g[i, j]), tol) for i in seams[x] for j in seams[y])

        return (dot(a, b) / (dot(a, a) * dot(b, b)).sqrt()).acos() * 180 / arb.pi()

    span = radar(0, 10) - radar(0, 7)
    if not 3 * separation > 2 * span > 0:
        raise ValueError("angular margin")
    keys = ["202612223", "202612278"]
    if [(rows[k]["origin"], rows[k]["mid"]) for k in keys] != [(0, 4), (0, 15)]:
        raise ValueError("not two returns to zero")
    rates = [arb(1), arb(1060563) / 1000000]
    comparisons = []
    for rate in rates:
        limits = [(1 - (arb(rows[k]["lower"]) / (2 * rate)) ** 2).sqrt() for k in keys]
        if not limits[0] > limits[1] > 0:
            raise ValueError("distance order")
        ceiling = 2 * limits[0] + limits[1]
        if not ceiling < 1:
            raise ValueError("bound did not separate")
        comparisons.append(
            dict(
                rate=bounds(rate),
                distances=[bounds(d)[1] for d in limits],
                sum_upper=bounds(ceiling)[1],
                excess_lower=bounds(1 - ceiling)[0],
            )
        )
    return dict(
        chart=calibration["chart"],
        keys=keys,
        separation_lower=float(separation),
        radar_difference=bounds(span),
        comparisons=comparisons,
    )


def report():
    with ctx.workprec(144):
        rows = cover()
        return dict(
            forecast=packet.digest(alt.FORECAST),
            station=station(rows),
            tightest=min(rows, key=lambda k: rows[k]["radius_upper"]),
            rows=rows,
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
