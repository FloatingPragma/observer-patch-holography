"""Compare entire released packets at equal ages and one sweep apart."""

from math import hypot, prod, sin

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import RATE, Sector
from ...source import check_chart
from ..free_records.box import cli
from . import quartet
from .read import COUNTS


def cut_return(s):
    """Each edge of a tree is used once. Distinct species must stay on their sides."""

    def keep(a, b, field):
        if a == b:
            return 1
        new = field + CHARGE_THIRDS[b] - CHARGE_THIRDS[a]
        w = hypot(RATE, (new * new - field * field) / 216)
        return 1 - (RATE * sin(w) / w) ** 2

    tags = dict(zip(s.owners, s.initial, strict=True))
    return prod(
        keep(tags[i], tags[j], f)
        for (i, j), f in zip(s.edges, s.fluxes[0], strict=True)
    )


def odd(a, b):
    aa, bb = np.vdot(a, a).real, np.vdot(b, b).real
    np.testing.assert_allclose([aa, bb], 1, atol=2e-11, rtol=0)
    orthogonal = b - a * (np.vdot(a, b) / aa)
    return float(np.vdot(orthogonal, orthogonal).real / (2 * bb))


def range_case(contacts, t):
    s = Sector(contacts, {0: t, 12: 1, 16: 1}, (-1, -2))
    period = len(s.layers)
    reports = []
    for n in COUNTS:
        a = s.evolve(n)
        b = s.evolve(n + period)
        # In the copying control, the two words at count two leave different
        # position marks. Propagate the incoherent mixture, starting a new sweep.
        if n >= period:
            rho = sum(
                abs(x) ** 2 * np.outer(z, z.conj())
                for x, e in zip(s.evolve(period), np.eye(len(a)), strict=True)
                if abs(x) > 0
                for z in [s.evolve(n - period, e)]
            )
            marked = float((1 - np.trace(rho @ rho).real) / 2)
        else:
            marked = None
        at_12 = sum(
            abs(x) ** 2
            for w, x in zip(s.words, a, strict=True)
            if w[s.owners.index(12)] == t
        )
        reports.append(
            dict(
                count=n,
                at_12=float(at_12),
                same=odd(a, a),
                offset=odd(a, b),
                marked_same=marked,
            )
        )
    return dict(
        label=t,
        period=period,
        exterior=list(s.exterior),
        cut_return=cut_return(s),
        comparisons=reports,
    )


def star_case(mounted):
    _, _, s = quartet.source(mounted)
    launch, _ = quartet.instrument(s)
    ops = [quartet.contact(s, k) for k in range(len(s.edges))]
    v = launch, launch
    period = len(s.layers)
    saved = {}
    reports = []
    for n in range(max(COUNTS) + period + 1):
        if n in COUNTS:
            saved[n] = v
        if n - period in saved:
            a, c = saved.pop(n - period)
            reports.append(
                dict(
                    count=n - period,
                    same=odd(a, a),
                    offset=odd(a, v[0]),
                    whole_offset=odd(c, v[1]),
                )
            )
        if n < max(COUNTS) + period:
            v = quartet.step(s, v, s.layers[n % period], ops)
    return dict(period=period, cut_return=cut_return(s), comparisons=reports)


def read(mounted=False):
    chart = check_chart(mounted)
    edges = tuple(tuple(c["edge"]) for c in chart["contacts"])
    return dict(
        source=chart,
        range_cases=[range_case(edges, t) for t in (2, 3, 5)],
        star=star_case(mounted),
    )


if __name__ == "__main__":
    cli(read, __file__)
