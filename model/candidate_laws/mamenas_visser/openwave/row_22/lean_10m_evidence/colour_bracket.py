"""Test an SU(3) colour bracket on the 10M archived centre's ordinary triplet turns."""

from itertools import combinations, permutations
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from ..archive_colour_families import measure as archive
from .collective_readout import recorded_owners


STATIONS = (611420, 611427)
ORDER_SHOTS = 2**26
BRACKET_SHOTS_PER_TERM = 2048


def port_generators(owner):
    """First five distinct active settings on the centre's port 0, in service order."""
    archive.replay_owner(owner)  # Checks all 24,000 original terminal bits.
    port = 0
    assert port not in [p for p, _ in owner["gateways"]]
    sector_start = 3 * (owner["sector_word"] & 1)
    sector = slice(sector_start, sector_start + 3)
    words = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype=np.uint8).reshape(1000, 33)
    selected, turns, seen = [], [], set()
    for sweep, bank in enumerate(words, start=1):
        order = range(30) if sweep % 2 else range(29, -1, -1)
        for i in order:
            edge = law.LABELLING[i]
            count = int(bank[i]).bit_count()
            setting = (edge, min(count, 4))
            if port not in edge or count == 0 or setting in seen:
                continue
            seen.add(setting)
            selected.append({"sweep": sweep, "ports": edge, "bank_byte": int(bank[i])})
            turns.append(sim.rotation(*edge, count)[sector, sector].real)
            if len(turns) == 5:
                return selected, turns
    raise ValueError("Expected five distinct enrolled turns")


def native_menu():
    """Check the full finite 12 x 12 x 9 settings, including inactive entries."""
    menus = 0
    for p in range(12):
        for q in range(12):
            for count in range(9):
                r = sim.rotation(p, q, count)
                assert not np.any(r.imag) and not np.any(r[:3, 3:]) and not np.any(r[3:, :3])
                for a in (r[:3, :3].real, r[3:, 3:].real):
                    np.testing.assert_allclose(a.T @ a, np.eye(3), atol=2e-14, rtol=0)
                    assert abs(np.linalg.det(a) - 1) < 2e-14
                menus += 1
    return menus


def signed_words(inputs, reference):
    """Expand the alternating sum of four nested brackets into 24 x 16 paths."""
    words = []
    for order in permutations(range(4)):
        inversions = sum(i > j for i, j in combinations(order, 2))
        branches = [((-1)**inversions, reference)]
        for i in reversed(order):
            x = inputs[i]
            branches = [(sign, x @ product) for sign, product in branches] + [
                (-sign, product @ x) for sign, product in branches
            ]
        words.extend(sign * product for sign, product in branches)
    assert len(words) == 384
    return np.array(words)


def colour_reference():
    elementary = np.eye(3)
    x = np.outer(elementary[0], elementary[1])
    y = np.outer(elementary[0], elementary[2])
    inputs = [x-x.T, 1j*(x+x.T), y-y.T, 1j*(y+y.T)]
    for a in inputs:
        np.testing.assert_array_equal(a.conj().T, -a)
        assert a.trace() == 0
    return inputs, inputs[0]


def bracket_read(inputs, reference, labs):
    paths = signed_words(inputs, reference)
    total = paths.sum(axis=0)
    # A coherent reference maps input axis 0 to output axis 1. The product
    # arm uses five contractions. The relative sign is a calibrated pi phase.
    amplitudes = paths[:, 1, 0].real
    assert np.all(np.abs(amplitudes) <= 1 + 1e-14)
    rates = (1 + np.clip(amplitudes, -1, 1)) / 2
    n = BRACKET_SHOTS_PER_TERM
    counts = [int(lab.binomial(n, rates).sum()) for lab in labs]
    signed_means = [2 * k / (n * len(paths)) - 1 for k in counts]
    return total, {"positive_sign_counts": counts, "shots_per_station": n * len(paths),
                   "measured_signed_means": signed_means, "prediction": float(amplitudes.mean())}


def run():
    owner = recorded_owners()[0]
    assert owner["reported_row"] == 7940505
    selected, turns = port_generators(owner)
    rng = [np.random.default_rng(seed) for seed in STATIONS]
    # Replay the earliest two active booked turns on new axis-0 preparations
    # and park the sign words when reversing their order.
    a, b = turns[:2]
    rates = np.array([1 - (y @ x)[0, 0]**2 for x, y in ((a, b), (b, a))])
    counts = [station.binomial(ORDER_SHOTS, rates) for station in rng]
    order_contrasts = [float((k[1] - k[0]) / ORDER_SHOTS) for k in counts]
    # Six comparisons: two contrasts and four bracket-arm signed means.
    radius_order = sqrt(log(2*6/.01) / ORDER_SHOTS)
    radius_bracket = sqrt(2*log(2*6/.01) / (384 * BRACKET_SHOTS_PER_TERM))
    assert min(order_contrasts) > radius_order
    native = [(r-r.T)/2 for r in turns]
    # The skew axis of a booked turn is its generator axis times sin(theta).
    def axis(x):
        return [x[2, 1], x[0, 2], x[1, 0]]
    first, second = native[:2]
    third = first @ second - second @ first
    axes = np.array([axis(x) for x in (first, second, third)])
    np.testing.assert_allclose(axes[2], np.cross(*axes[:2]), atol=2e-14, rtol=0)
    volume = float(np.linalg.det(axes))
    assert volume > 0.015 and all(-1 < (r.trace()-1)/2 < 1 for r in turns[:2])
    native_total, native_read = bracket_read(native[:4], native[4], rng)
    np.testing.assert_allclose(native_total, 0, rtol=0, atol=2e-14)
    su3, ref = colour_reference()
    su3_total, su3_read = bracket_read(su3, ref, rng)
    # Gaussian integer paths with exact, small binary-representable entries.
    np.testing.assert_array_equal(su3_total, -12 * ref)
    assert all(abs(x) < radius_bracket for x in native_read["measured_signed_means"])
    assert all(x > radius_bracket for x in su3_read["measured_signed_means"])
    return {"row": owner["reported_row"], "port": 0, "original_click_bits_reproduced": 24000,
            "ordinary_six_coordinate_settings": native_menu(), "five_archive_settings": selected,
            "two_booking_order_rates": rates.tolist(), "two_booking_replay_counts": [k.tolist() for k in counts],
            "order_shots_per_arm": ORDER_SHOTS, "reverse_minus_forward": order_contrasts,
            "two_axes_and_their_bracket_determinant": volume,
            "simultaneous_order_error_99": radius_order, "native": native_read,
            "colour_control": su3_read, "simultaneous_signed_mean_error_99": radius_bracket}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

