"""Finite three-upper preparation and exact sign and range certificates."""

from fractions import Fraction as F
from itertools import product
from math import pi, sin, sqrt
from hashlib import sha256
import json

from ...research.free_records.box import cli
from ...research.strings.finite import root_upper
from ...research.strings.study import amplitude
from ..local_energy.binding import apparatus

FIRST, CELLS, CUT, COUNTS = 104, 100, 24, 100
UNIT = 1 << 20


def prepare(cells=CELLS, cut=CUT):
    taper = [round(UNIT * sin(pi * (k + 1) / (cells + 1))) for k in range(cells)]
    modes = {}
    for a, g, h in product(range(2), range(cut), range(cut)):
        x = a, a + 1 + g, a + 2 + g + h
        z = amplitude(x, (1 + sqrt(10)) / 2)
        modes[x] = round(UNIT * z.real), round(UNIT * z.imag)
    return taper, modes


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def banks(taper, modes):
    # Translation of a whole local sign orbit changes the envelope index,
    # leaving only the zero- and one-cell autocorrelations in each norm.
    e = [sum(a * b for a, b in zip(taper, taper[d:])) for d in (0, 1)]
    total = e[0] * sum(dot(a, a) for a in modes.values())
    orbits = set()
    for x in modes:
        for j in {a - d for a in x for d in range(3)}:
            ext = tuple(a - j + j % 2 for a in x if not j <= a <= j + 2)
            if ext:
                orbits.add((j % 2, ext))
    first = [0, 0]
    second = [0, 0]
    for j, ext in orbits:
        # One occupied or one vacant site in the triple. Reflect odd starts.
        sites = []
        for lone in range(3) if not j else (2, 1, 0):
            x = sorted(
                (*ext, *(j + i for i in range(3) if (i == lone) == (len(ext) == 2)))
            )
            shift = x[0] // 2
            a, b = modes.get(tuple(i - 2 * shift for i in x), (0, 0))
            sites.append((shift, (a, b) if shift % 2 == 0 else (-a, -b)))
        (sa, (a, b)), (sc, (c, d)), (sf, (f, g)) = sites

        def square(terms):
            return sum(dot(m, n) * e[abs(i - k)] for i, m in terms for k, n in terms)

        first[j] += square([(sa, (a, b)), (sc, (-c, -d))])
        second[j] += square(
            [(sa, (a - b, b + a)), (sc, (c + d, d - c)), (sf, (-2 * f, -2 * g))]
        )
    signs = [
        (F(x, 2 * total), F(y, 8 * total)) for x, y in zip(first, second, strict=True)
    ]
    q = sum(p + 2 * r for p, r in signs)
    z = -F(e[1], e[0])
    return q, z, signs


def certificate(q, z, r, sharp=True):
    assert -1 <= z <= 1 and r > 2
    # Upper rational enclosures on the penalty and slope, lower on the margin.
    root5 = root_upper(F(5))
    c = root_upper((1 + z) / 2)
    margin = 2 * (3 - root5) - F(4, 3)
    factor = 3 * root_upper(F(2)) if sharp else F(45, 2)
    error = factor * F(355, 113) ** 2 / (r - 2) ** 2
    numerator = q - F(4, 3) + F(4, 5) * root5 * c + error
    assert numerator >= 0
    return 1 - numerator / margin


def read(mounted=False):
    chart = apparatus(mounted)
    sites = chart["sites"]
    assert len(sites) == 457
    taper, modes = prepare()
    q, z, signs = banks(taper, modes)
    lo, hi = FIRST, FIRST + 2 * CELLS - 1 + 2 * CUT
    assert lo >= COUNTS + 2 and hi + COUNTS + 2 < len(sites)
    same = F(
        sum(dot(a, a) for x, a in modes.items() if len({i % 2 for i in x}) == 1),
        sum(dot(a, a) for a in modes.values()),
    )
    integer_source = [taper, [list(key + value) for key, value in modes.items()]]
    digest = sha256(
        json.dumps(integer_source, separators=(",", ":")).encode()
    ).hexdigest()
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        sites=len(sites),
        indices=[lo, hi],
        endpoints=[sites[i] for i in (lo, hi)],
        alternating_counts=COUNTS,
        cells=CELLS,
        gap_cutoff=CUT,
        integer_unit=UNIT,
        source_sha256=digest,
        signs=[[str(a), str(b)] for a, b in signs],
        q=str(q),
        translation=str(z),
        values=[float(q), float(z)],
        full_swap_70=str(same),
        full_swap_probability=float(same),
        robust_70_ppm=int(certificate(q + F(1, 1000), z + F(1, 10000), 70) * 10**6),
        bounds=[
            dict(
                gap_below=r,
                coarse=float(certificate(q, z, r, False)),
                guaranteed_ppm=int(certificate(q, z, r) * 10**6),
            )
            for r in (30, 40, 50, 70, 90)
        ],
    )


if __name__ == "__main__":
    cli(read, __file__)
