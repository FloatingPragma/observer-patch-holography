"""Independent relays and product preparations bracketing the entropy maximum."""

import json
from pathlib import Path

import numpy as np

from . import colour_ruler as c


def bases():
    yield c.ONE
    x = np.arange(3)
    for k in range(3):
        yield np.exp((2j * np.pi / 3) * (np.outer(x, x) + k * x**2)) / np.sqrt(3)


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=3e-13)


def test_classical_settings_both_sides():
    # These launches need no entangled source. The probe port is independent.
    alike = np.zeros((9, 9), complex)
    distinct = np.zeros_like(alike)
    for base in bases():
        same(base @ base.conj().T, c.ONE)
        for i, x in enumerate(base):
            for j, y in enumerate(base):
                ray = np.kron(x, y)
                rho = np.outer(ray, ray.conj())
                if i == j:
                    alike += rho / 12
                else:
                    distinct += rho / 24
    same(alike, c.invariant(0))
    same(distinct, c.invariant(0.5))
    data = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())[
        "invariant_initial_odd"
    ]
    for label, w, f in [
        ("1/6", 1 / 3, 11 / 24),
        ("1/3", 2 / 3, 1 / 2),
        ("1/2", 1, 13 / 24),
    ]:
        gh = w * distinct + (1 - w) * alike
        row = data[label]
        out = c.channel(gh, "D", "H", c.COLOUR)
        same(out, (3 * f - 1) / 2 * c.COLOUR + ((1 - f) / 2) * c.ONE)
        same(c.local_reading(gh), row["local_active_odd"])
        a, b, _ = row["paths"]["DH"]["unturned_plus_minus_zero"]
        same((3 * a + 2 * b - 1) / 2, f)
        same(a, f)
        same(row["paths"]["DI"]["full_gain"], (2 - 3 * (2 * f - 2 / 3)) / 8)


def test_explicit_measure_and_prepare_at_reference():
    lottery = [*c.COLOUR, *(c.ONE - c.COLOUR - c.COLOUR.conj())]

    def relay(x):
        return sum(np.trace(r @ x) * r for r in lottery) / 8

    units = np.eye(9).reshape(9, 3, 3)
    blank = c.channel(np.eye(9) / 9, "D", "H", units)
    for e, got in zip(units, blank, strict=True):
        same(got, relay(e))
    # The control relay has the same one-receiver channel as the native blank.
    # A single active contact passes 2/3 while the next fresh contact gives 5/12.
    for (a, dest), f in [("GD", 2 / 3), ("DH", 1 / 2), ("DI", 5 / 12)]:
        out = c.channel(np.eye(9) / 9, a, dest, c.COLOUR)
        same(np.einsum("aij,aji->a", out, c.COLOUR), f)


def test_entropy_is_stationary_only_to_first_order_in_the_transfer():
    def h(p):
        return -p * np.log(p) - (1 - p) * np.log(1 - p)

    def readings(s):
        f = 1 / 3 + s / 2
        z = (1 - s) * np.log(6) + s * np.log(3)
        noise = h(f) + (1 - f) * np.log(2)
        return np.array([h(s), z, 2 * noise])

    t = 1e-4
    lo, mid, hi = [readings(1 / 3 + i * t) for i in (-1, 0, 1)]
    np.testing.assert_allclose(
        (hi - lo) / (2 * t), np.log(2) * np.array([1, -1, -1]), atol=2e-8, rtol=0
    )
    np.testing.assert_allclose(
        (hi + lo - 2 * mid) / t**2, [-4.5, 0, -2], atol=5e-7, rtol=0
    )


def test_two_false_positives():
    # Positive-only re-preparation can beat the naive benchmark on A alone.
    p = c.COLOUR
    overlap = np.einsum("aij,bji->ab", p, p).real
    reverse = np.einsum("aij,bji->ab", p.conj(), p).real
    a = (overlap**2).sum() / 48
    b = (overlap * reverse).sum() / 48
    same([a, b, (3 * a + 2 * b - 1) / 2], [0.6, 0.1, 0.5])
    # The same odd rate does not guarantee uniformity within a sector.
    v = np.eye(9)[0] * np.sqrt(2 / 3) + (np.eye(9)[5] - np.eye(9)[7]) / np.sqrt(6)
    gh = np.outer(v, v)
    active = (gh + c.medium(gh, "G") / 3) / 2
    same(c.local_reading(gh), 1 / 3)
    a, b, _ = c.frequencies(gh, "D", "H", c.turns(c.ports(), 0))
    same((3 * a + 2 * b - 1) / 2, 0.5)
    assert np.linalg.eigvalsh(active)[-1] > 0.5
