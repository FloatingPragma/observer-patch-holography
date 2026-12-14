"""Probe the real rounded pulse with separate full-swap probabilities."""

from collections import defaultdict
from fractions import Fraction as F
import json

from . import stress_packet as m


def test_exact_replay_and_second_moment():
    data = json.loads(m.OUT.read_bytes())
    assert data == m.read()
    assert data["matched_metric"] is None
    (q,), (p,), d, x, y = [
        list(map(F, data["exact"][key])) for key in ("Q", "P", "active", "M1", "M2")
    ]
    source = json.loads(m.SOURCE.read_bytes())
    banks = [F(a) + 2 * F(b) for a, b in source["signs"]]
    assert q == sum(banks) and p == banks[0] - banks[1]
    assert d[0] == F(source["signs"][0][0])
    assert F("0.31615896") < p / q < F("0.31615897")
    pressure = [q - 2 * (a + b) for a, b in zip(d, d[1:])]
    for g in pressure:
        assert F("0.000144") < g - p * p / q < F("0.000319")
    # Only full registered sweeps for the variance, including detector alignment.
    v = [(b / q - (a / q) ** 2) for a, b in zip(x, y, strict=True)]
    z = (v[4] - 2 * v[2] + v[0]) / 8
    assert z == (pressure[0] + 2 * pressure[1] + pressure[2]) / (4 * q) - (p / q) ** 2
    assert F("0.00016590") < z < F("0.00016592")
    assert data["separated"]["active"] == ["3/2", "27/14", "9/7", "12/7"]
    assert data["separated"]["residual"] == ["0", "3/7", "6/7"]


def first_sweep(modes, cells):
    # Direct amplitudes on a short support, no translation or moment decoder.
    v = {
        tuple(x + 2 * k for x in sites): complex(*amp)
        for k in range(cells)
        for sites, amp in modes.items()
    }
    totals = []
    for parity in [0, 1]:
        odds = 0
        for j in range(-parity, 56, 2):
            # The sparse two-body turn, including creation of missing amplitudes.
            diff = defaultdict(complex)
            for word, value in v.items():
                if (j in word) != (j + 1 in word):
                    base = tuple(x for x in word if x != j and x != j + 1)
                    diff[base] += value if j in word else -value
            for key, z in diff.items():
                odds += int(8 * z.real) ** 2 + int(8 * z.imag) ** 2
                for r, sign in [(j, -1), (j + 1, 1)]:
                    word = tuple(sorted((*key, r)))
                    v[word] = v.get(word, 0) + sign * (1 + 1j) * z / 2
        totals.append(F(odds, 128 * 64**parity))
        v = {w: 8 * z for w, z in v.items() if z != 0}
    return sum(totals)


def test_held_second_layer_without_signed_triples():
    taper, modes = m.trio.prepare()
    # A keeps the occupied cells. B tests only neighbouring cells.
    single = first_sweep(modes, 1)
    cross = first_sweep(modes, 2) - 2 * single
    norm = sum(a * a + b * b for a, b in modes.values())
    e0 = sum(a * a for a in taper)
    e1 = sum(a * b for a, b in zip(taper, taper[1:]))
    prediction = (e0 * single - e1 * cross) / (e0 * norm)
    record = json.loads(m.OUT.read_bytes())
    assert prediction == sum(map(F, record["exact"]["active"][:2]))
