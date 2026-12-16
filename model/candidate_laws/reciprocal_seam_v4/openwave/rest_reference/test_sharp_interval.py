"""Enclose six sharp-return menus and both minimum separations on the actual guides."""

from itertools import combinations, product
import json

from flint import acb, acb_mat, arb, ctx

from . import sharp_return as s


def enclose(energy, n):
    """Direct eight-seat gates, including the electric price on waiting seats."""
    turns = []
    for first in (0, 1):
        h = acb_mat(8, 8)
        for j, numerator in enumerate(energy):
            h[j, j] = arb(numerator) / 108
        for j in range(first, 7, 2):
            for a, b in product((j, j + 1), repeat=2):
                h[a, b] += (1 if a == b else -1) * arb.pi() / 4
        turns.append((h * acb(0, -1)).exp())
    v = acb_mat(8, 1)
    v[4, 0] = 1
    rates = []
    for turn in turns * 3:
        v = turn * v
        rates.append(abs(v[4, 0]) ** 2)

    repeat = acb_mat(8, n)
    for j in range(8):
        block, k = divmod(j - 1, n)
        repeat[j, k] = -1 if block * (n // 2) % 2 else 1
    out = turns[1] * turns[0] * repeat
    m = acb_mat([[out[i + 1, j] for j in range(n)] for i in range(n)])
    lines = m.eig(multiple=True)
    gaps = [abs((a / b).arg()) for a, b in combinations(lines, 2)]
    return rates, gaps


def test_sharp_menu():
    archive = json.loads(s.b.sg.INPUT.read_bytes())
    receipt = json.loads(s.OUT.read_bytes())
    menu = {(r["n"], r["strength"]): r for r in receipt["menu"]}
    live = {(r["n"], r["strength"]): r for r in s.bank()}
    assert len(receipt["menu"]) == len(menu) == 6
    assert set(menu) == set(live) == set(product((2, 4, 6), (3, 9)))
    with ctx.workprec(128):
        tol = arb("1e-12")
        cache = {}
        for src in archive["sources"]:
            for setting in src["settings"]:
                sector, ix = s.b.sg.guide(src, setting)
                e = [sum(f * f for f in sector.fluxes[i]) for i in ix]
                energy = tuple(x - e[0] for x in e)
                n = next(k for k in (2, 4, 6) if energy[k:] == energy[:-k])
                key = (n, abs(energy[1]))
                if energy not in cache:
                    cache[energy] = enclose(energy, n)
                rates, gaps = cache[energy]
                for row in (menu[key], live[key]):
                    for bound, value in zip(rates, row["returns"], strict=True):
                        assert abs(bound - arb(value)) < tol
                    assert all(gap > arb(row["gap"]) - tol for gap in gaps)
                    assert any(gap < arb(row["gap"]) + tol for gap in gaps)
        assert len(cache) == 12
        for i, target in ((4, "5.50e-6"), (5, "2.695e-5")):
            for (left, (a, _)), (right, (b, _)) in combinations(cache.items(), 2):
                if left != tuple(-x for x in right):
                    assert abs(a[i] - b[i]) > arb(target)
