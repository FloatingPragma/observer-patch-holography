"""Common-reference addition/removal spectrum from reciprocal flux and swap records."""

from __future__ import annotations

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def chamber(length, lowers, electric=True):
    """Integer 16 H. Bit 0 is the remote end and the last bit faces the bridge."""
    words = [w for w in range(1 << length) if w.bit_count() == lowers]
    index = {word: i for i, word in enumerate(words)}
    table = []
    matrix = np.zeros((len(words), len(words)), dtype=np.int64)
    for i, word in enumerate(words):
        flux2 = []
        neighbors = []
        charge = 0
        for j in range(length - 1):
            charge += 1 - 2 * ((word >> j) & 1)
            flux2.append(3 * charge)
            pair = (word >> j) & 3
            dest = word ^ (3 << j) if pair in (1, 2) else word
            neighbors.append(dest)
            matrix[i, i] += 8 + (charge**2 if electric else 0)
            matrix[i, index[dest]] -= 8
        table.append([word, flux2, neighbors])
    return words, table, matrix


def ground(matrix):
    energies, vectors = np.linalg.eigh(matrix)
    vector = vectors[:, 0]
    vector *= np.sign(vector.sum())
    # Adjacent swaps connect the chamber at fixed weight. If v is a strictly
    # positive rational test vector, min(Hv/v) <= E0 <= max(Hv/v) follows
    # by taking the scalar product with the positive ground vector.
    integer = [int(round(float(x) * 10**17)) for x in vector]
    assert min(integer) > 0
    bounds = [Fraction(int(num), 16 * den) for num, den in zip(matrix.astype(object) @ integer, integer)]
    return float(energies[0] / 16), vector, (min(bounds), max(bounds))


def transfer_element(words, reference, plus_words, plus, end):
    """Single end flip amplitude <g5|lower><upper|g4> at L=8."""
    top = 1 << end
    final = dict(zip(plus_words, plus))
    return float(sum(a * final[w | top] for w, a in zip(words, reference) if not w & top))


def measure():
    native = json.loads((HERE / "native.json").read_text())
    full = {}
    short = {}
    for bank in native["banks"]:
        assert bank["bridge_thirds"] == bank["transfer"] * 3
        for record in bank["chambers"]:
            for length in (2, 4, 6, 8):
                region = record if length == 8 else record["parked_outer_bonds"][str(length)]
                n = region["lowers"]
                words, table, matrix = chamber(length, n)
                packed = json.dumps(table, separators=(",", ":")).encode()
                assert sha256(packed).hexdigest() == region["table_sha256"]
                assert len(words) == region["words"] and region["cut_thirds"] == -3 * n
                if length == 8 and n not in full:
                    energy, vector, bounds = ground(matrix)
                    full[n] = (energy, vector, bounds, words, matrix)
                elif length < 8:
                    short[length, n] = ground(matrix)[0]
    short_pair = {}
    for length in (2, 4, 6):
        balanced = length // 2
        short_pair[str(length)] = round(short[length, balanced+1] + short[length, balanced-1]
                                        - 2*short[length, balanced], 10)

    e0, v0, b0, words, _ = full[4]
    ep, vp, bp, wp, hp = full[5]
    em, vm, bm, wm, hm = full[3]
    assert [255 ^ w for w in reversed(wp)] == wm
    np.testing.assert_array_equal(hp[::-1, ::-1], hm)
    pair_bounds = (bp[0] + bm[0] - 2*b0[1], bp[1] + bm[1] - 2*b0[0])
    # Round OUTWARD, retaining rigorous integer bounds on the clock interval.
    unit = 10**9
    pair_nano = [int(pair_bounds[0] * unit // 1), -int((-pair_bounds[1] * unit) // 1)]
    assert pair_nano[0] > 0 and pair_nano[1] - pair_nano[0] <= 2

    # Both ends are oriented toward the transfer seam. Its two local
    # amplitudes multiply, and are conjugate by weak-label reversal.
    add = transfer_element(words, v0, wp, vp, end=7)
    rm = sum(v0[i] * vm[wm.index(w ^ 128)] for i,w in enumerate(words) if w & 128)
    assert abs(add-rm) < 1e-12
    pair_amplitude = add * rm
    occ0 = np.array([[(w >> j) & 1 for j in range(8)] for w in words]).T @ v0**2
    occp = np.array([[(w >> j) & 1 for j in range(8)] for w in wp]).T @ vp**2
    assert np.isclose((occp-occ0).sum(), 1)
    def electric_mean(n, vector):
        _, table, _ = chamber(8, n)
        return sum(float(p) * sum(f*f for f in flux)/144
                   for p, (_, flux, _) in zip(vector**2, table))

    field_increment = electric_mean(5, vp) - electric_mean(4, v0)
    gap = ep + em - 2*e0
    total_gap = gap + 0.25
    # A shift per lower acts on both chambers and inside the initial double.
    # Staging uses eight lowers (one in the double), transfer always keeps eight.
    def prices(lam):
        return [ep - e0 + lam, em - e0 - lam]
    assert np.isclose(sum(prices(.5)), gap)
    assert np.isclose(sum(prices(-.5)), gap)

    # Deleting electric energy while keeping the native dressed swap and its
    # unchanged flux record leaves a connected graph Laplacian in each sector.
    for n in (3, 4, 5):
        _, _, parked = chamber(8, n, electric=False)
        assert np.all(parked.sum(axis=1) == 0)
    return {
        "one_chamber_ground_native_units": {str(n): round(full[n][0], 10) for n in (3,4,5)},
        "whole_pair_line": round(total_gap, 10),
        "single_chamber_internal_field_increment": round(field_increment, 10),
        "single_chamber_odd_exchange_increment": round(ep-e0-field_increment, 10),
        "bridge_field_work": 0.25,
        "pair_after_bridge_subtraction": round(gap, 10),
        "pair_after_subtraction_bounds_1e-9": pair_nano,
        "symmetrized_cost_per_charge": round(gap/2, 10),
        "single_costs_add_remove_lambda_half": [round(x,10) for x in prices(.5)],
        "ground_line_weight_per_transfer_direction": round(pair_amplitude**2, 10),
        "oriented_bridge_current_weight": round(pair_amplitude**2 / 4, 10),
        "excess_lower_profile_remote_to_bridge": (occp-occ0).round(8).tolist(),
        "pair_after_subtraction_by_shorter_active_length": short_pair,
        "zero_electric_gain_pair_gap": 0,
    }


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    modes = arg.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--verify", action="store_true")
    args = arg.parse_args()
    readings = HERE / "spectrum.json"
    result = measure()
    if args.write:
        readings.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    elif json.loads(readings.read_text()) != result:
        raise ValueError("Spectrum disagrees with saved observer calculation")
    print(json.dumps(result, indent=2))
