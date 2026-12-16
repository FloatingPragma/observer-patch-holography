"""Test a weight derivative of the three-write action using a sharp BK visit."""

from fractions import Fraction as F
import json
from math import hypot, sin
from pathlib import Path

from . import balanced_signal as bs

OUT = Path(__file__).with_suffix(".json")
MENU = ((0, 0), (1, 0), (-1, 0), (2, 0), (0, -2), (0, 2))


def predict(e2, powers, inv):
    """Conditional third-write powers and the pre-visit link, no magnetic signs."""
    stay, hop = powers
    u = sum(c * (m - s - F(1, 9)) for c, s, m in zip(inv, stay, hop, strict=True)) / 2
    g, unit = bs.calibration()
    d = unit * float(F(1, 2) - e2 - u)
    w = hypot(g, d)
    return u, 0.5 - d / g * (g * sin(w) / w) ** 2


def panel(t, u, inv):
    p, labels, e, pairs, bk = bs.prepare(t, u)
    g = p.chart
    pair = [g.index[d] for d in (bk, bk[::-1])]
    raw = [F()] * len(g.area)
    bs.launch(p, labels, e, raw, pairs)
    advance = bs.pw.iw.wave.advance
    prior = [F(), F()]
    for _ in range(2):
        e, raw = advance(g, e, raw)
        for k, i in enumerate(pair):
            prior[k] += raw[i] ** 2
    e2 = e[bk]
    assert e2.denominator == 1
    sector = bs.fr.pw.Sector([bk], {a: labels[a] for a in bk}, [int(e2)])
    assert sector.exterior == tuple(
        sum(e[a, b] for b in g.rows[a] if b > 0 and b not in bk) for a in sector.owners
    )
    assert sector.fluxes == ((e2,), (e2 - 1,))
    probs = abs(sector.evolve(1)) ** 2
    powers = []
    for word, (value,) in zip(sector.words, sector.fluxes, strict=True):
        branch = e.copy()
        bs.fr.outside.add(branch, bk, value - e2)
        stock = labels | dict(zip(sector.owners, word, strict=True))
        bs.fr.check_charges(branch, stock)
        _, last = advance(g, branch, raw)
        powers.append([last[i] ** 2 for i in pair])
    shift, odd = predict(e2, powers, inv)
    held = bs.trial(t, u, True)
    assert abs(odd - held["odd"]) < 1e-12
    assert shift == F(held["last"])
    return dict(
        t=t,
        u=u,
        E2=int(e2),
        rates=probs.tolist(),
        powers=[list(map(str, r)) for r in powers],
        derivative=[
            str((b + m) * c**2) for b, m, c in zip(prior, powers[0], inv, strict=True)
        ],
        shift=str(shift),
        odd_prediction=odd,
        odd_held=held["odd"],
    )


def report():
    inv = bs.inverse_weights(bs.trial(0, 0, True))
    return dict(
        inverse_weights=list(map(str, inv)), rows=[panel(*s, inv) for s in MENU]
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
