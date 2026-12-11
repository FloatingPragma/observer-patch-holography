"""Independent checks of the absolute field preparation and the coherent native columns."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.colour_exchange_source import native


def saved():
    return json.loads((native.HERE / "native.json").read_bytes())


def test_complete_gauss_preparation_and_two_sided_source_contact():
    job = native.preparation()
    assert job == {k: saved()[k] for k in job}
    assert list(native.ring_addresses()) == job["ring"]
    flux = defaultdict(Fraction)
    for (a, b), value in zip(job["edges"], job["initial_outward_thirds"], strict=True):
        flux[a] += Fraction(value)
        flux[b] -= Fraction(value)
    stocks = dict(job["stocks_before_colour_assignment"])
    assert flux == {a: CHARGE_THIRDS[s] for a, s in stocks.items()}
    assert sum(flux[a] for a in job["ring"]) == 10
    assert sum(flux.values()) == 0
    assert set(job["ring"]).isdisjoint(job["faces_receiver_launch"][1])


def test_signed_native_columns_and_absolute_field_hashes():
    data = saved()
    entries = data["ordered_colour_columns_op_in_out_amplitude_halves_coin_collar_delta"]
    assert {(op, a, b) for op, a, b, *_ in entries} == {
        (op, a, b) for op in ("repair", "exchange", "withhold") for a in (1, 2, 3) for b in (1, 2, 3)
    }
    for op, a, b, x, y, halves, coin, collar, dq in entries:
        if op == "withhold":
            assert [x, y, halves, coin, collar, dq] == [a, b, 2, None, None, 0]
            continue
        if op == "exchange":
            term = swap_term(a, b)
        else:
            term, = repair_terms(a, b)
        assert [x, y, halves, coin, collar, dq] == [
            term.left, term.right, 2 * term.amplitude, None, term.collar, term.flux
        ]
    for name, spec in native.PANELS.items():
        heads, digest = native.expected_pilot(data, *spec)
        assert data["pilots"][name] == heads
        assert data["absolute_endpoint_traces_sha256"][name] == digest
    p = data["pilots"]
    assert p["delay"][1:] == p["mark"][:-1]
    assert all(row[0] == "0" for row in p["shutter"])
    assert [Fraction(r[0]) for r in p["mark"][:3]] == [0, Fraction(1, 3), Fraction(5, 9)]
    assert [[-Fraction(v) for v in row] for row in p["mark"]] == [
        [Fraction(v) for v in row] for row in p["reverse"]
    ]


def test_coherent_quarter_sweep_from_independent_pair_permutations():
    # Coordinates are (green site, blue site). All integers through the last booking
    # are below 2**11, so binary complex arithmetic on the unnormalised sums is exact.
    words = list(permutations(range(10), 2))
    basis = {w: i for i, w in enumerate(words)}
    images = []
    for a in range(10):
        b = (a + 1) % 10
        local = dict(zip((a, b), (b, a), strict=True))
        images.append([basis[(local.get(g, g), local.get(z, z))] for g, z in words])
    records = saved()["coherent_quarter_exchange_sweep"]
    assert {(r["blue"], r["sign"]) for r in records} == {
        (b, sign) for b in range(2, 10) for sign in (-1, 1)
    }
    for r in records:
        v = np.zeros(90, dtype=complex)
        b = r["blue"]
        v[basis[1, b]], v[basis[0, b]] = 1, r["sign"]
        for image in images:
            v = v + 1j * v[image]
        weights = v.real**2 + v.imag**2
        green = [int(sum(w for (g, _), w in zip(words, weights, strict=True) if g == site))
                 for site in range(10)]
        assert sum(green) == r["denominator"] == 2**11
        assert green == r["terminal_green_position_weights"]
        assert green[0] == (546 if r["sign"] == 1 else 482)
