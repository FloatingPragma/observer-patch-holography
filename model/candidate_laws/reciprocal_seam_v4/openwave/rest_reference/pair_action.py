"""Dispersion at rest from the two unmodified contacts on the paired guide."""

from functools import cache
from itertools import product
from math import factorial
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from . import branch_ratio as b

OUT = Path(__file__).with_suffix(".json")
TRIAL = 0.04


def blocks(field):
    """Finite matrices for trial vectors only. The enclosure keeps all exits."""
    width = b.R
    lower, upper = b.gates(field)
    d = 4 * width
    parts = np.zeros((2, 3, d, d), complex)
    keys = list(product(range(2), map(int, b.OFFSETS)))
    col = {key: i for i, key in enumerate(keys)}
    for t in (0, 1):
        for p, (x, r) in enumerate(keys):
            y = x + r
            a = x + (1 if x == t else -1)
            z = y + (1 if y % 2 == t else -1)
            for i, j in product((x, a), (y, z)):
                k = col.get((i % 2, j - i))
                if k is not None:
                    w = lower[i % 2, x]
                    if y != a:
                        w *= upper[j % 2, y % 2]
                    parts[t, i // 2 + 1, k, p] = w
    return [
        ((n == 0) * parts[1, 1] - (1j**n) * parts[1, 0] - ((-1j) ** n) * parts[1, 2])
        @ parts[0, 1]
        / factorial(n)
        for n in range(7)
    ]


def jet(f, k, ops):
    """Bordered solves with every nonconstant trial perpendicular to the first."""
    off, pair = b.lines(f, 0)
    lam = [np.exp(-1j * (off[k] + (2 * f + 3) / 36))]
    v = pair[:, k]
    a = [v]
    N = len(v)
    lu = lu_factor(ops[0] - lam[0] * np.eye(N) + np.outer(v, v.conj()))
    for n in range(1, 7):
        t = sum(ops[j] @ a[n - j] for j in range(1, n + 1)) - sum(
            lam[j] * a[n - j] for j in range(1, n)
        )
        z = np.vdot(v, t)
        lam.append(0 if n % 2 else z)
        if n < 6:
            vec = lu_solve(lu, lam[n] * v - t)
            vec -= v * np.vdot(v, vec)
            a.append(vec)
    return lam, a


def exact_ops(f):
    """Arb replay in relative coordinates, with no spatial truncation."""
    g = arb.pi() / 4
    d = arb(2 * f + 3) / 36

    def turn(x):
        return (acb_mat([[g, -g], [-g, g + x]]) * acb(0, -1)).exp()

    lower, upper = turn(d), turn(0)

    @cache
    def entries(x, r):
        y = x + r
        result = {}
        for s, t in product((x, 1 - x), (y, y + 1 - 2 * (y % 2))):
            if s == t:
                continue
            a = lower[s, x]
            if 1 - x != y:
                a *= upper[t % 2, y % 2]
            other = s + (1 if s == 1 else -1)
            for i, j in product((s, other), (t, t - 1 + 2 * (t % 2))):
                if i == j:
                    continue
                w = a * lower[i % 2, s]
                if other != t:
                    w *= upper[j % 2, t % 2]
                key = i % 2, j - i, i // 2
                result[key] = result.get(key, 0) + w
        return result

    def apply(v, n):
        out = {}
        scale = {
            a: -(acb(0, -a) ** n) / factorial(n) if a else int(n == 0)
            for a in (-1, 0, 1)
        }
        for p, w in v.items():
            for (i, j, a), u in entries(*p).items():
                if a or n == 0:
                    add(out, (i, j), scale[a] * u * w)
        return out

    return apply


def add(a, k, x):
    a[k] = a.get(k, 0) + x


def dot(a, b):
    return sum(x.conjugate() * b.get(k, 0) for k, x in a.items())


def norm(a):
    return sum(abs(v) ** 2 for v in a.values()).sqrt()


def errors(lam, a, apply):
    """Bound each scalar error D and coefficient vector error E recursively."""
    ww = [
        dict(
            zip(
                product(range(2), map(int, b.OFFSETS)),
                map(lambda t: acb(complex(t)), row),
                strict=True,
            )
        )
        for row in a
    ]
    z = [acb(complex(t)) for t in lam]
    vnorm = list(map(norm, ww))
    gap = arb("0.009")
    base = apply(ww[0], 0)
    for k, v in ww[0].items():
        add(base, k, -z[0] * v)
    d0 = norm(base) / vnorm[0] + abs(abs(z[0]) - 1)
    E = [abs(vnorm[0] - 1) + 2 * d0 / gap]
    D = [d0]
    assert d0 < arb("2e-13") and abs(vnorm[0] - 1) < arb("1e-12")
    for n in range(1, 7):
        src = {}
        err = arb(0)
        for j in range(1, n + 1):
            for k, v in apply(ww[n - j], j).items():
                add(src, k, v)
            err += E[n - j] / factorial(j)
            if j < n:
                for k, v in ww[n - j].items():
                    add(src, k, -z[j] * v)
                err += abs(z[j]) * E[n - j] + D[j] * (vnorm[n - j] + E[n - j])
        D.append(
            abs(dot(ww[0], src) - z[n]) + E[0] * norm(src) + err
            if n % 2 == 0
            else arb(0)
        )
        if n < 6:
            for k, v in apply(ww[n], 0).items():
                add(src, k, v)
            for k, v in ww[n].items():
                add(src, k, -z[0] * v)
            for k, v in ww[0].items():
                add(src, k, -z[n] * v)
            E.append(
                abs(dot(ww[0], ww[n]))
                + E[0] * vnorm[n]
                + (norm(src) + d0 * vnorm[n] + abs(z[n]) * E[0] + err) / gap
            )

    return D


@cache
def coefficients(f):
    """Enclose angular coefficients. The two lines are isolated by branch_ratio."""
    with ctx.workprec(128):
        ops = blocks(f)
        apply = exact_ops(f)
        phases = []
        data = []
        for k in range(2):
            lam, a = jet(f, k, ops)
            d = errors(lam, a, apply)
            z = [acb(complex(v)) for v in lam]
            phases.append(-z[0].arg() + arb(0, 2 * d[0]))
            row = []
            for n in (2, 4, 6):
                v = (1 - 2 * k) * (z[n] * z[0].conjugate()).imag
                err = d[n] + d[0] * abs(z[n])
                assert err < arb({2: "1e-8", 4: ".0002", 6: "3.5"}[n])
                row.append(v + arb(0, err))
            # In the sixth coefficient of sin(x), remove the cubic term.
            row[2] += row[0] ** 3 / 6
            data.append(row)

        # Chord separation from the other line and from the rest of the arc.
        m = (phases[1] - phases[0]) / 2
        assert 2 * m.sin() > arb(".0091")
        assert all(abs(w - arb(2 * f + 3) / 36) < arb(".97") for w in phases)
        (x, y, z), (u, v, w) = data
        r = x / u
        intercept = (y - r * v) / x**2
        slope = (z - r * w) / x**2 - 2 * intercept * y / x
        avg = (x + u) / 2
        second = (u - x) / 2
        fourth = (v - y) / 2
        return dict(
            lower_q2=x,
            lower_q4=y,
            upper_q2=u,
            upper_q4=v,
            lower_q6=z,
            upper_q6=w,
            ratio=r,
            offset_test=intercept,
            offset_slope=slope,
            ratio_slope=(y * u - v * x) / u**2,
            mismatch_floor=x**2 - u**2,
            gap=m,
            speed_squared=2 * m * avg,
            wave_q4=avg**2 + m * (y + v),
            centre_q2=second,
            centre_q4=fourth,
            centre_q6=(w - z) / 2,
            wave_q6=m * (z + w) + avg * (y + v),
            inferred_lower=2 * m * u / (x + u),
            inferred_upper=2 * m * x / (x + u),
        )


def gap_readout(f):
    """One holder at rest interferes opposite branches at the same pitch."""
    v = np.zeros((2 * b.CENTRE, 2 * b.CENTRE, 2), complex)
    pair = b.lines(f, 0)[1].reshape(2, -1, 2)
    for x in range(-4, 6):
        v[b.CENTRE + x, b.CENTRE + x + b.OFFSETS] = (
            (-1) ** (x // 2) * pair[x % 2] / np.sqrt(5)
        )

    def intensity(w):
        return (abs(w[..., 0, None] + b.Z * w[..., 1, None]) ** 2).sum(axis=(0, 1))

    norms = intensity(v)
    rates = []
    for n in range(3):
        if n:
            for t in range(2):
                b.turn(v, f, t)
        rates.append(intensity(v[b.CENTRE : b.CENTRE + 1]) / norms)
    c = (np.array(rates) * norms) @ b.Z.conj() / 4
    return dict(
        norms=norms.tolist(),
        rates=np.array(rates).tolist(),
        half_angle=float(-np.angle(c[1] / c[0]) / 2),
        min_contrast=float(min(abs(c))),
    )


def forecast(f, q):
    a = coefficients(f)
    m = a["gap"]
    u = arb(q) ** 2
    leading = (m**2 + a["speed_squared"] * u).sqrt() - m
    fourth = (m**2 + a["speed_squared"] * u + a["wave_q4"] * u**2).sqrt() - m
    centre = a["centre_q2"] * u + a["centre_q4"] * u**2
    return leading, centre, fourth


def panel(f, q):
    leading, centre, fourth = forecast(f, q)
    raw = [b.ports(f, q, i) for i in range(2)]
    measured = []
    for r in raw:
        norms = np.asarray(r["norms"])
        c = (np.array([*r["rates"], r["neighbour"]]) * norms) @ b.Z.conj() / 4
        measured.append([np.angle(c[3] / c[0]), -np.angle(c[2] / c[0]) / 2])
    (pitch0, s0), (pitch1, s1) = measured
    return dict(
        q=q,
        pitch=[pitch0, pitch1],
        drift=(s0 + s1) / 2,
        increment=(s1 - s0) / 2,
        prediction=dict(
            leading=float(leading), drift=float(centre), increment=float(fourth)
        ),
        ports=raw,
    )


def result():
    panels = []
    for f in (-1, 0):
        sites = b.source(f)[0]
        a = coefficients(f)
        panels.append(
            dict(
                field=f,
                at_rest=gap_readout(f),
                coefficients={k: float(x) for k, x in a.items()},
                probes=[panel(f, q) for q in (TRIAL, -TRIAL)],
            )
        )
    return dict(manifest=b.sg.PIN, source=b.sg.SOURCE, sites=sites, panels=panels)


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2, allow_nan=False) + "\n")
