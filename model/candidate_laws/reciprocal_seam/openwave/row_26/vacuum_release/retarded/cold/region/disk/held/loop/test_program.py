"""Independent edge replay, phase signs and controls."""

from fractions import Fraction as Q
from itertools import pairwise, product

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.loop import (
    program as p,
)


def apparatus():
    # 18 by 18 periodic c2 chart. The full trace stays inside this support.
    def wrap(z):
        return tuple((w + 27) % 54 - 27 for w in z)

    rings = {f: tuple(map(wrap, p.ring(f))) for f in product(range(-9, 9), repeat=2)}
    edges = {p.edge(a, b) for r in rings.values() for a, b in pairwise(r + r[:1])}
    assert len(edges) == 3 * 18**2
    initial = {(x, p.LOWER): 1 for x in p.STAR if x != p.LOWER}
    chart = ElectricField(edges, initial, faces=rings.values())
    inventory = {x: p.STAR.get(x, 4) for e in edges for x in e}
    base = {e: chart.read(*e) for e in edges}

    def apply(w, retrace=False):
        for a, b in p.word(w, retrace):
            t = swap_term(inventory[a], inventory[b], chart.read(a, b))
            chart.apply_term(a, b, t)
            inventory[a], inventory[b] = t.left, t.right
        assert all(t == p.STAR.get(x, 4) for x, t in inventory.items())
        assert all(
            v == CHARGE_THIRDS[inventory[x]] for x, v in chart.divergence().items()
        )

    def read():
        electric = {e: chart.read(*e) - base[e] for e in edges}
        magnetic = {f: chart._magnetic[r] for f, r in rings.items()}
        return [{x: v for x, v in row.items() if v} for row in (electric, magnetic)]

    return chart.step, apply, read


def test_full_exchange_and_field_records_on_every_seam():
    for sign in (1, -1):
        advance, apply, read = apparatus()
        f = {p.ORIGIN: sign}
        trace, phase = p.sequence(f, 2)
        for (step, w), (z, b, *_) in zip(p.slots(f, 2), trace, strict=True):
            if step:
                advance()
            apply(w)
            assert read() == [p.boundary(z), b]
        assert read() == [{}, {}] and phase == Q(3, 2)


def test_omission_and_null():
    step, apply, read = apparatus()
    for advance, w in p.slots(p.UNIT, 1):
        if advance:
            step()
        apply(w, retrace=True)
        assert read() == [{}, {}]
    start, trim, _hold, *_ = p.slots(p.UNIT, 1)
    apply(start[1])
    step()
    apply(trim[1])
    assert read()[1][p.ORIGIN] == 18
    step()
    edges, flux = read()
    assert edges and flux[p.ORIGIN] == 18
    step()
    assert read()[1][p.ORIGIN] == 4


def test_nonradial_and_doubled_sources():
    for f in ({(0, 0): 2}, {(1, 0): 1, (-1, 0): -1, (0, 1): 2}, {}):
        F = p.lap(f)
        energy = Q(p.dot(F, F), 12)
        history, total = p.sequence(f, 7)
        assert history[2:9] == [({}, p.add((3, F)), energy, energy)] * 7
        assert total - p.sequence(f, 6)[1] == energy


def test_weyl_sign_against_two_free_shears():
    # One nonconstant mode. Exponentiate the actual c4 factors at low occupation.
    a = np.diag(np.sqrt(np.arange(1, 128)), 1)
    z, b = 3 * (a + a.T), -3j * (a - a.T)
    h, kappa, lam, F = 1 / 3, 18, 3, 1.2
    free = expm(-1j * h * (b @ b) / (2 * kappa)) @ expm(
        -1j * h * lam * (z @ z) / (2 * kappa)
    )
    held = expm(1j * 3 * F * z / kappa)
    pulse = expm(1j * F * b / kappa)
    observed = (pulse @ free @ held)[:, :3]
    target = (held @ free)[:, :3]
    np.testing.assert_allclose(
        observed, np.exp(1j * F**2 / 12) * target, atol=1e-11, rtol=0
    )
    assert np.linalg.norm(observed - np.exp(-1j * F**2 / 12) * target) > 0.2


def test_clock_difference_from_two_binary_readings():
    def quadrature(pair):
        return complex(*(2 * x - 1 for x in pair))

    for period in (192, 384):
        readings = p.counts(period)

        def ratio(n):
            r = readings[str(n)]
            ref = quadrature(r["reference"])
            assert abs(ref) > 0.99
            return quadrature(r["either_sign"]) / ref

        for n in (1, 2, 5):
            assert abs(ratio(n) / ratio(0) - np.exp(3.5j * n)) < 1e-11
