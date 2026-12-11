"""Short-dwell response of the two pickups from local native word walks."""

import argparse
from fractions import Fraction
from itertools import permutations
import json
from math import ceil, floor, isqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, diags

from ....electric import CHARGE_THIRDS
from ...row_14.neutral_singlet_profile import measure as chamber

HERE = Path(__file__).resolve().parent


def closed_chamber():
    """Rebuild the row-14 accepted line before either exterior gate opens."""
    _, flux, _, _, placements, lift, int_lift, twice_exchange = chamber.make_registers()
    h18 = 9 * twice_exchange + diags((flux**2).sum(axis=1), dtype=int)
    energies, eig = eigh((lift.T @ h18 @ lift).toarray() / 18)
    assert energies[0] < 2 < energies[1]
    psi = lift @ eig[:, 0]
    assert np.linalg.norm(h18 @ psi / 18 - energies[0] * psi) < 1e-10
    colours = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    words = []
    for lower in placements:
        for colour in colours:
            stocks = iter(colour)
            interior = tuple(5 if i in lower else next(stocks) for i in range(8))
            words.append((0, *interior, 0))
    # A rational trial vector in exactly the integer singlet embedding.
    block = int_lift[:90, :5].toarray()
    weights = np.linalg.lstsq(block, psi.reshape(-1, 90).T, rcond=None)[0].T
    coords = np.rint(1e16 * weights).astype(np.int64)
    z = [int(x) for x in int_lift @ coords.ravel()]
    # The exact line count at cutoff two restricts the residual bound to this singlet.
    assert chamber.inertia_below(
        (int_lift.T @ h18 @ int_lift).toarray(),
        (int_lift.T @ int_lift).toarray(),
        2, 1,
    ) == 1
    energy = Fraction(round(1e14 * energies[0]), 10**14)
    norm2 = sum(v * v for v in z)
    hz = integer_action(h18, z)
    residual2 = sum(
        (h * energy.denominator - 18 * energy.numerator * v) ** 2
        for h, v in zip(hz, z)
    )
    leakage2 = Fraction(residual2, norm2 * (18 * energy.denominator) ** 2) / (2 - energy) ** 2
    assert energy < 2 and leakage2 < Fraction(1, 10**20)
    return words, psi, z, leakage2


def one_exchange(words):
    """(I-S)/2 summed over the nine open contacts, in units of 1/18."""
    reached = dict.fromkeys(words)
    neighbours = []
    for word in words:
        moves = []
        for edge in range(len(word) - 1):
            if word[edge] == word[edge + 1]:
                continue
            moved = list(word)
            moved[edge], moved[edge + 1] = moved[edge + 1], moved[edge]
            target = tuple(moved)
            reached[target] = None
            moves.append(target)
        neighbours.append(moves)
    destination = {word: i for i, word in enumerate(reached)}
    rows, cols, coeff = [], [], []
    for col, moves in enumerate(neighbours):
        rows.extend([col, *(destination[w] for w in moves)])
        cols.extend([col] * (len(moves) + 1))
        coeff.extend([9 * len(moves), *([-9] * len(moves))])
    kinetic = coo_matrix(
        (coeff, (rows, cols)), shape=(len(reached), len(words)), dtype=int
    ).tocsr()
    return tuple(reached), kinetic


def material(words):
    labels = np.asarray(words)
    prefix = np.cumsum(np.asarray(CHARGE_THIRDS)[labels], axis=1)
    assert np.all(prefix[:, -1] == 0)
    centre_sum = (labels != 0) @ np.arange(labels.shape[1])
    contrasts = np.count_nonzero(np.diff(labels != 0, axis=1), axis=1)
    return prefix[:, :-1], contrasts, centre_sum - 36, labels[:, 0] != 0, labels[:, -1] != 0


def generator36(kinetic, flux, contrasts, winding, twice_gain, common_slope, displacement):
    energies36 = 36 * 8 * contrasts + twice_gain * np.sum((flux + winding) ** 2, axis=1)
    energies36 += 36 * common_slope * displacement
    return 2 * kinetic + diags(energies36, shape=kinetic.shape, dtype=int)


def integer_action(matrix, vector):
    """Unbounded integer arithmetic for the proof witness."""
    m = matrix.tocoo()
    result = [0] * m.shape[0]
    for r, c, value in zip(m.row.tolist(), m.col.tolist(), m.data.tolist()):
        result[r] += value * vector[c]
    return result


def certify_initial_drift(z, leakage2, first36, second36, displacement):
    h1 = integer_action(first36, z)
    h2 = integer_action(second36, h1)
    h3_inside = integer_action(second36.T, h2)
    meter = displacement.tolist()
    norm2 = sum(v * v for v in z)
    direct = sum(3 * d * v * v for d, v in zip(meter, h2))
    cross = sum(4 * d * u * v for d, u, v in zip(meter, h1, h3_inside))
    trial = Fraction(direct - cross, 12 * 8 * 36**4 * norm2)
    # ||X|| <= 1 for the centred mean occupied index. At most four load
    # contrasts and nine unit exchange terms. |prefix| <= 6, |f| = 1.
    h_bound = 9 + 4 * 8 + Fraction(9 * (6 + 1)**2, 18)
    c4_bound = (2 * h_bound)**4 / 24
    # Norm of the difference of the pure state density operators <= 2 sqrt(leakage2).
    root_upper = Fraction(1 + isqrt(floor(leakage2 * 10**40)), 10**20)
    uncertainty = 2 * c4_bound * root_upper
    bounds = [7_400_000, 7_600_000]
    assert bounds[0] < (trial - uncertainty) * 10**9
    assert (trial + uncertainty) * 10**9 < bounds[1]
    return bounds


def coefficients(psi, first, second, meters):
    """For real inputs, <X(t)> = t² c2 + t⁴ c4 + O(t⁶), with X psi = 0."""
    h1 = first @ psi
    h2 = second @ h1
    # h1 vanishes outside the first neighbourhood, so just this part of H³ is needed.
    h3_inside = second.T @ h2
    result = {}
    for name, meter in meters.items():
        assert np.all(meter[:len(psi)] == 0)
        local = meter[:len(h1)]
        quadratic = h1 @ (local * h1)
        quartic = (h2 @ (meter * h2)) / 4 - (h1 @ (local * h3_inside)) / 3
        result[name] = [float(quadratic), float(quartic)]
    return result


def run():
    initial, psi, z, leakage2 = closed_chamber()
    first_words, k01 = one_exchange(initial)
    second_words, k12 = one_exchange(first_words)
    f0, contrasts0, x0, _, _ = material(initial)
    f1, contrasts1, x1, _, _ = material(first_words)
    _, _, x2, left, right = material(second_words)
    meters = {"centre_owner_index": x2 / 8, "left_pickup": left, "right_pickup": right}
    closing0 = np.asarray([bool(w[0]) != bool(w[-1]) for w in initial])
    closing1 = np.asarray([bool(w[0]) != bool(w[-1]) for w in first_words])

    def actions(winding, twice_gain, common_slope, terminal_work):
        first = generator36(
            k01, f0, contrasts0 + terminal_work * closing0, winding, twice_gain, common_slope, x0
        )
        second = generator36(
            k12, f1, contrasts1 + terminal_work * closing1, winding, twice_gain, common_slope, x1
        )
        return first, second

    def measure(winding, twice_gain=2, common_slope=0, terminal_work=0):
        first, second = actions(winding, twice_gain, common_slope, terminal_work)
        return coefficients(psi, first / 36, second / 36, meters)

    by_winding = {w: measure(w) for w in range(-2, 3)}
    for w, result in by_winding.items():
        mirror = by_winding[-w]
        assert abs(result["centre_owner_index"][0]) < 1e-12
        assert np.allclose(result["left_pickup"][0], 0.25, atol=1e-12, rtol=0)
        assert np.allclose(result["right_pickup"][0], 0.25, atol=1e-12, rtol=0)
        assert np.allclose(result["left_pickup"], mirror["right_pickup"], atol=1e-11, rtol=0)
        assert np.allclose(result["centre_owner_index"], -np.array(mirror["centre_owner_index"]), atol=1e-11, rtol=0)
    # A common load ramp is a changed diagonal action used to challenge the reader.
    # Switching the electric work off retains the same nine vacancy/stock exchanges.
    no_electric = measure(1, twice_gain=0)
    common = measure(1, common_slope=1)
    common_reversed = measure(-1, common_slope=1)
    assert common["centre_owner_index"][1] + common_reversed["centre_owner_index"][1] < -0.01
    half = {f: measure(f, twice_gain=1) for f in (-1, 0, 1)}
    closed_work = measure(1, terminal_work=1)
    assert abs(closed_work["centre_owner_index"][1] - by_winding[1]["centre_owner_index"][1]) > 0.001
    signed = certify_initial_drift(z, leakage2, *actions(1, 2, 0, 0), x2)
    prior = json.loads((chamber.HERE / "readings.json").read_bytes())
    assert prior["manifest_sha256"] == chamber.rings.MANIFEST
    cut = prior["electric_singlet"]["seam_cuts"]["6"]["interval_millionths"]
    # Q_inner is reported in e. In integer thirds q²=3-2q and reflection gives
    # E(q² at an end) = 3 + 3 E(Q_inner/e). Scale the 99% joint cut interval.
    predicted = [-(3 + 3 * Fraction(x, 10**6)) / (48 * 81) for x in reversed(cut)]
    action_min, action_max = (
        Fraction(x, 10**6) for x in prior["exchange_action_per_dimer_booking_millionths"]
    )
    booking = [predicted[0] * action_max**4, predicted[1] * action_min**4]
    for f in (1, 2):
        for side in ("left_pickup", "right_pickup"):
            even = ((by_winding[f][side][1] + by_winding[-f][side][1]) / 2
                    - by_winding[0][side][1]) / f**2
            assert predicted[0] < even < predicted[1]
    for side in ("left_pickup", "right_pickup"):
        half_even = (half[1][side][1] + half[-1][side][1]) / 2 - half[0][side][1]
        assert predicted[0] < 4 * half_even < predicted[1]

    def rounded(result):
        return {name: [round(v, 9) for v in pair] for name, pair in result.items()}

    return {
        "word_neighbourhood_sizes": [len(initial), len(first_words), len(second_words)],
        "taylor_coefficient_order": [2, 4],
        "native_winding_thirds": {str(w): rounded(r) for w, r in by_winding.items()},
        "plus_one_centroid_quartic_certified_billionths": signed,
        "row14_cut_even_pickup_quartic_per_winding_squared_billionths": [
            floor(predicted[0] * 10**9), ceil(predicted[1] * 10**9)
        ],
        "same_coefficient_per_fourth_power_of_calibrated_dimer_bookings_billionths": [
            floor(booking[0] * 10**9), ceil(booking[1] * 10**9)
        ],
        "electric_work_off_at_plus_one": rounded(no_electric),
        "electric_action_F_squared_over_36_same_filter_at_plus_one": rounded(half[1]),
        "closing_load_work_active_closing_exchange_parked_at_plus_one": rounded(closed_work),
        "added_unit_slope_per_stock_owner_index_at_minus_one": rounded(common_reversed),
        "added_unit_slope_per_stock_owner_index_at_plus_one": rounded(common),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(), indent=2) + "\n"
    if args.write:
        (HERE / "early-release.json").write_text(receipt, encoding="utf-8")
    else:
        assert json.loads(receipt) == json.loads((HERE / "early-release.json").read_text())
