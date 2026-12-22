"""Recover three independent increments using only the six training thresholds."""

import json
from itertools import product

from flint import arb, acb, arb_mat, ctx
import numpy as np

from ....unison_reply import front, packet
from ....unison_loom import reader
from ...watch import ratio
from .. import ambiguity as am
from . import runs


def threshold(pair):
    a, b = pair
    if not 0 <= a < b <= 1 or b - a != 2.0**-runs.DEPTH:
        raise ValueError("invalid threshold")
    return arb((a + b) / 2, (b - a) / 2 + 1.0e-9)


def fringe(brackets):
    p, q, r = [threshold(pair) for pair in brackets]
    return acb(p - r, p + r - 2 * q), p + r - q


def operations():
    # Address and path from the same deliveries in both settings.
    data = {}
    for (name, s, j, n), (key, (i, t, h)) in zip(
        runs.cases(False), runs.load(False), strict=True
    ):
        if key != name:
            raise ValueError("inventory")
        prefix = (front._words(i)[:3], t["lab"][:3], t["lo"][:3], t["hi"][:3])
        if s not in data:
            data[s] = (reader.layout(i), *prefix)
        for a, b in zip(prefix, data[s][1:], strict=True):
            np.testing.assert_array_equal(a, b)
    return [am.path(*data[s]) for s in (0, 1)]


def expansion(paths):
    # Expand by choosing either the axial or the transverse projector per tick.
    axis = am.frame(1, (1 + arb(5).sqrt()) / 2)
    P = am.acb_mat([[a * b for a in axis] + [0, 0] for b in axis] + [[0] * 5] * 2)
    Q = am.diag([1] * 3 + [0] * 2) - P
    coeff = []
    for d in product((0, 1), repeat=3):
        row = []
        for path in paths:
            static = am.diag([1] * 5)
            a = static
            for j, M in zip(d, path, strict=True):
                static = M * static
                a = M * (Q if j else P) * a
            row.append(a[0, 0].conjugate() * static[3, 3] * acb(0, -1))
        coeff.append(row)
    rho = (3 + arb(5).sqrt()) / 2
    freq = [[arb.pi() / 6 * (j - rho) for j in d] for d in product((0, 1), repeat=3)]
    return coeff, freq


def value(coeff, freq, x):
    terms = [
        acb(0, sum(u * v for u, v in zip(row, x, strict=True))).exp() for row in freq
    ]
    residual = []
    jac = []
    for s in (0, 1):
        y = [a[s] * b for a, b in zip(coeff, terms, strict=True)]
        f = sum(y)
        derivative = [
            acb(0, 1) * sum(a * b for a, b in zip(v, y, strict=True))
            for v in zip(*freq, strict=True)
        ]
        residual.append(f)
        jac.extend([[d.real for d in derivative], [d.imag for d in derivative]])
    return residual, arb_mat(jac)


def cover(paths, target, depth=15):
    """Octree cover of every x in [0,2.1]^3 consistent with the two contrasts."""
    coeff, freq = expansion(paths)
    # Remainder of exp(i t) after the linear term has magnitude <= t²/2.
    curvature = [
        sum(
            abs(row[s]) * sum(abs(x) for x in freq[j]) ** 2 / 2
            for j, row in enumerate(coeff)
        )
        for s in (0, 1)
    ]
    pending = [(0, 0, 0)]
    levels = []
    for k in range(depth + 1):
        half = arb(21) / (20 * 2**k)
        pad = [arb(0, c * half**2) for c in curvature]
        kept = []
        count = 0
        for address in pending:
            x = [(2 * i + 1) * half for i in address]
            central, J = value(coeff, freq, x)
            error = []
            for y, v, b in zip(target, central, pad, strict=True):
                r = y - v
                error.extend([r.real + b, r.imag + b])
            if any(
                abs(v) > half * sum(abs(u) for u in row)
                for v, row in zip(error, J.tolist(), strict=True)
            ):
                continue
            count += 1
            # Apply a left inverse to the linear part if one is certified.
            A = J.transpose()
            gram = A * J
            if gram.det() > 0:
                delta = gram.solve(A * arb_mat([[v] for v in error]))
                if any(abs(d) > half for d in delta.entries()):
                    continue
                if any(
                    not u.overlaps(v)
                    for u, v in zip((J * delta).entries(), error, strict=True)
                ):
                    continue
            kept.append(address)
        levels.append([len(pending), count, len(kept)])
        if not kept:
            raise ValueError("no compatible timing")
        if k < depth:
            pending = [
                tuple(2 * i + j for i, j in zip(address, child, strict=True))
                for address in kept
                for child in product((0, 1), repeat=3)
            ]
    step = half * 2

    def hull(coords, d):
        return [
            ratio.bounds(min(coords) * step)[0],
            ratio.bounds((max(coords) + d) * step)[1],
        ]

    return dict(
        depth=depth,
        levels=levels,
        kept=[list(v) for v in kept],
        increments=[hull(c, 1) for c in zip(*kept, strict=True)],
        total=hull([sum(row) for row in kept], 3),
    )


def infer():
    panels = runs.brackets(False)
    paths = operations()
    settings = []
    z = []
    for s in (0, 1):
        training = [panels[s, j] for j in (0, 1, 2)]
        c, forecast = fringe(training)
        z.append(c)
        nominal, J, p = am.evaluate(paths[s], [1, 1, 1])
        if not c.overlaps(nominal) or any(
            not threshold(t).overlaps(y) for t, y in zip(training, p[:3], strict=True)
        ):
            raise ValueError("nominal compatibility")
        settings.append(
            dict(
                training=training,
                sinusoid=ratio.bounds(forecast),
                nominal=[ratio.bounds(u) for u in p],
            )
        )
    return paths, dict(settings=settings, cover=cover(paths, z))


def report():
    with ctx.workprec(160):
        paths, result = infer()
        held = runs.brackets(True)
        for s, panel in enumerate(result["settings"]):
            band = panel["fourth"] = held[s, 3]
            for lo, hi in (panel["sinusoid"], panel["nominal"][3]):
                if not band[0] <= hi + 1.0e-9 or not lo <= band[1] + 1.0e-9:
                    raise ValueError("held reading")
        box = [arb(v) + arb(0, arb("1e-8")) for v in am.CENTRE]
        alt = am.evaluate(paths[1], box)[2][3]
        result["rival"] = ratio.bounds(alt)
        if not alt > threshold(held[1, 3]):
            raise ValueError("insufficient separation")
        count = []
        for book, _ in (runs.TRAIN, runs.TEST):
            inventory = json.loads(book.read_bytes())["cases"]
            count.append(
                dict(
                    book=packet.digest(book),
                    arms=len(inventory),
                    seals=sum(len(v["seals"]) for v in inventory.values()),
                    writes=sum(v["writes"] for v in inventory.values()),
                )
            )
        result["receipts"] = count
        result["forecast"] = packet.digest(runs.HERE / "FORECAST.md")
        return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
