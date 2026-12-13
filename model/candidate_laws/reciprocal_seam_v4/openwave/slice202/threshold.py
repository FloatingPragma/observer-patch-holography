"""A prepared neutral triple on the new supplier route. Exact integer detector banks."""

from cmath import exp
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import asin, atan, cos, pi, sin, sqrt
from pathlib import Path

from ...research.strings.finite import root_upper
from ...research.strings.study import amplitude
from ..calibration.inertia import parameter
from ..transfer.branch import K0

CELLS, CUT, UNIT = 300, 80, 1 << 30
HERE = Path(__file__).resolve().parent


def prepare(cells=CELLS, cut=CUT, high=False):
    def rounded(z):
        return round(UNIT * z.real), round(UNIT * z.imag)

    taper = [
        rounded(sin(pi * (j + 1) / (cells + 1)) * exp(2j * K0 * j))
        for j in range(cells)
    ]
    t = parameter(3, K0, high)
    modes = {}
    for p, g, h in product(range(2), range(cut), range(cut)):
        x = p, p + 1 + g, p + 2 + g + h
        modes[x] = rounded(amplitude(x, t))
    return taper, modes


def banks(taper, modes):
    # e = sum conjugate(w_j) w_(j+1), with w extended by zero.
    norm = sum(a * a + b * b for a, b in taper)
    u = sum(a * c + b * d for (a, b), (c, d) in zip(taper, taper[1:]))
    v = sum(a * d - b * c for (a, b), (c, d) in zip(taper, taper[1:]))
    total = norm * sum(a * a + b * b for a, b in modes.values())
    orbits = set()
    for x in modes:
        for j in {a - i for a in x for i in range(3)}:
            ext = tuple(a - j + j % 2 for a in x if not j <= a <= j + 2)
            if ext:
                orbits.add((j % 2, ext))
    first, second = [0, 0], [0, 0]
    for j, ext in orbits:
        sites = []
        for lone in range(3) if not j else (2, 1, 0):
            x = sorted(
                (*ext, *(j + i for i in range(3) if (i == lone) == (len(ext) == 2)))
            )
            s = x[0] // 2
            a, b = modes.get(tuple(i - 2 * s for i in x), (0, 0))
            sites.append((s, a, b))
        (sa, a, b), (sc, c, d), (sf, f, g) = sites

        def square(terms):
            # amplitude in cell m is sum_i (x_i + i y_i) w_(m+s_i)
            t = 0
            for i, x, y in terms:
                for k, z, w in terms:
                    assert abs(k - i) <= 1
                    t += (x * z + y * w) * (norm if i == k else u) - (x * w - y * z) * (
                        k - i
                    ) * v
            return t

        first[j] += square([(sa, a, b), (sc, -c, -d)])
        second[j] += square(
            [(sa, a - b, b + a), (sc, c + d, d - c), (sf, -2 * f, -2 * g)]
        )
    signs = [
        [F(x, 2 * total), F(y, 8 * total)] for x, y in zip(first, second, strict=True)
    ]
    q = sum(p + 2 * r for p, r in signs)
    return q, F(u, norm), F(v, norm), signs


def bounds(q, x, y, radius, error=F(0)):
    # error bounds each aggregate independently. Rational enclosures only.
    c0 = F(63245553, 10**8)
    slope = 2 / root_upper(5 + 4 * c0)
    # G(c) = 2(3-sqrt(5+4c)) - 4/3 (1-c); lower tangent at c0.
    g = 2 * (3 - root_upper(5 + 4 * c0)) - F(4, 3) * (1 - c0)
    # Outward bound on |G'(c0)|, since sqrt(5+4c0) > upper - 1e-12.
    lip = 4 / (2 / slope - F(1, 10**12)) - F(4, 3)
    assert g > 0 and lip > 0 and y > error and radius > 2
    c = root_upper((1 + x + error) / 2)
    assert c <= 1
    # Z0 = (-1 + 2i sqrt(6))/5, c0 is within 1e-8 of |(1+Z0)/2|.
    dot = (-(x + error) + 2 * (root_upper(F(6)) - F(1, 10**12)) * (y - error)) / 5
    spread = root_upper((1 - dot) / 2) + F(1, 10**8)
    penalty = 3 * root_upper(F(2)) * F(355, 113) ** 2 / (radius - 2) ** 2
    gap = 2 * (3 - root_upper(5 + 4 * c)) - q - error
    inside = 1 - (q + error - F(4, 3) * (1 - c) + lip * spread + penalty) / g
    return dict(
        cutoff=radius,
        tolerance=str(error),
        signed_margin_ppm=int(gap * 10**6),
        close_ppm=int(max(F(0), inside) * 10**6),
        spread_upper=float(spread),
    )


def frequency(n, k):
    return 2 * (atan(1 / n) - asin(cos(k) / sqrt(1 + n * n)))


def read():
    manifest = HERE / "receipts/level202-r13952/manifest.json"
    ref = json.loads(manifest.read_bytes())
    cfg = []
    for n in (1, 2, 3):
        p = asin(n / sqrt(15))
        e = frequency(n, p)
        cfg.append(dict(n=n, k=p, frequency=e, moving=e - p / 2))
    f1, f2, f3 = [p["moving"] for p in cfg]
    rows = []
    for high in (False, True):
        w, v = prepare(high=high)
        src = json.dumps(
            [w, [list(k + a) for k, a in v.items()]], separators=(",", ":")
        )
        q, x, y, signs = banks(w, v)
        rows.append(
            dict(
                branch="high" if high else "low",
                preparation_sha256=sha256(src.encode()).hexdigest(),
                q=str(q),
                z=[str(x), str(y)],
                sign_sums=[[str(a), str(b)] for a, b in signs],
                values=list(map(float, [q, x, y])),
                active_odd=float(signs[0][0]),
                bounds=[
                    bounds(q, x, y, r, e)
                    for r in (80, 120, 200, 300)
                    for e in (F(0), F(1, 10000))
                ],
            )
        )
    return dict(
        release=ref["release"],
        job=ref["job"],
        manifest_sha256=sha256(manifest.read_bytes()).hexdigest(),
        cells=CELLS,
        cutoff=CUT,
        unit=UNIT,
        preparations=rows,
        low_branch_minima=cfg,
        split_moving_gaps=[f1 + f2 - f3, 3 * f1 - f3],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    Path(__file__).with_suffix(".json").write_text(json.dumps(read(), indent=2) + "\n")
