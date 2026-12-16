"""A finite positive prefix lottery for a single charged receiver."""

from functools import cache
from itertools import combinations
import json
from pathlib import Path

from flint import acb_mat, arb_mat, ctx, fmpz_mat, fmpz_poly
import numpy as np

from ..row_26 import probe_guide as pg, probe_rank as panel
from . import neutral_balance as n

OUT = Path(__file__).with_suffix(".json")
ENTRY, SITE = "1544", 3


def sectors():
    """Integer projectors up to a common factor, from twice the odd sum."""
    z = np.zeros_like(n.ID, dtype=int)
    one = np.eye(20, dtype=int)
    for i, j in combinations(range(6), 2):
        order = np.arange(6)
        order[i], order[j] = j, i
        z += one - one[[n.WORDS.index(tuple(np.array(w)[order])) for w in n.WORDS]]
    assert not np.any(z @ n.F - n.F @ z)
    for k in (0, 6, 10, 12):
        p, den = one, 1
        for s in (0, 6, 10, 12):
            if s != k:
                p, den = p @ (z - s * one), den * (k - s)
        assert np.array_equal(z @ p, k * p)
        yield fmpz_mat(p.tolist()), den


def block(p, den):
    """Distinct nonconstant eigenvalue ratios, without solving for phases."""

    def trace(x):
        v = int(sum(x[i, i] for i in range(20)))
        assert v % den == 0
        return v // den

    rank = trace(p)
    a, b = [fmpz_mat((f * 32).astype(int).tolist()) for f in (n.F.real, n.F.imag)]
    x, y = p, p * 0
    powers = []
    coeff = [1]
    for j in range(1, rank * rank + 1):
        x, y = x * a - y * b, x * b + y * a
        powers.append(trace(x) ** 2 + trace(y) ** 2)
        v = -sum(h * t for h, t in zip(coeff, reversed(powers), strict=True))
        assert v % j == 0
        coeff.append(v // j)
    # Newton gives the polynomial for 1024 times each ratio.
    f = fmpz_poly([v * 1024**j for j, v in enumerate(reversed(coeff))])
    f = f // f.content()
    f = f // f.gcd(f.derivative())
    unit = fmpz_poly([-1, 1])
    assert f(1) == 0
    return rank, f // unit


@cache
def lottery():
    g = fmpz_poly([1])
    sizes = []
    for p, d in sectors():
        rank, w = block(p, d)
        sizes.append((rank, w.degree()))
        g = g * w // g.gcd(w)
    assert sizes == [(1, 0), (5, 12), (9, 72), (5, 16)]
    assert g.degree() == 100 and min(g) > 0
    return tuple(map(int, g))


def gram():
    """First 101 translates of the second home effect at this receiver."""
    with ctx.workprec(1024):
        _, op = panel.operators(pg.registration()[ENTRY], SITE, 2)
        f = acb_mat(n.F.tolist())
        h = f.conjugate().transpose()
        y = op
        a = []
        for _ in range(101):
            a.append(
                sum(
                    x.conjugate() * v
                    for x, v in zip(op.entries(), y.entries(), strict=True)
                ).real
            )
            y = h * y * f
        g = arb_mat([[a[abs(i - j)] for j in range(101)] for i in range(101)])
        det = g.det()
        assert det > 0
        return float(det)


def observations():
    """Terminal home effects after 2 through 33 spoke visits."""
    sheet = pg.registration()[ENTRY]
    s, _, x, pos = pg.open_guide(sheet, [SITE], [1])
    cycle = pg.gates(s)
    out = []
    for j in range(33):
        for gate in cycle:
            x = pg.advance(gate, x)
        if j:
            out.append(pg.effect(x, pos[:, -1] == 1))
    return np.array(out)


def average(ops, weights):
    p = np.array([v / sum(weights) for v in weights])
    acc = np.zeros_like(ops)
    for w in reversed(p):
        acc = w * ops + n.pull(n.F, acc)
    return acc


def reader():
    site = json.loads(panel.OUT.read_text())["guides"][ENTRY][SITE - 2]
    assert site["site"] == SITE
    return site


def decode(key, rates):
    w = reader()[key]["coefficients"]
    return np.asarray(w) @ np.r_[1, rates[: len(w) - 1]]


def receipt():
    tickets = lottery()
    ops = observations()
    smooth = average(ops, tickets)
    uniform = average(ops, [1] * 101)
    rows = []
    for word in ("004044", "040404"):
        i = n.WORDS.index(tuple(map(int, word)))
        rates = smooth[:, i, i].real
        rows.append(
            dict(
                word=word,
                home_2_to_33=rates.tolist(),
                short_Q=decode("short", rates),
                long_Q=decode("longer", rates),
                forecast_33=decode("predict_next", rates),
                actual_Q=n.Q[i, i].real,
                no_delay_Q=decode("longer", ops[:, i, i].real),
                uniform_Q=decode("longer", uniform[:, i, i].real),
            )
        )
    return dict(
        entry=ENTRY,
        site=SITE,
        receiver=reader()["receiver"],
        half_tickets=list(map(str, tickets[:51])),
        total=str(sum(tickets)),
        second_home_gram_det=gram(),
        trials=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
