"""Read a same-inventory target transition by reversing two boundary exchanges."""

import argparse
import json
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import atan2, ceil, cos, floor, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply
from scipy.stats import beta

from ....electric import CHARGE_THIRDS, swap_term
from ..neutral_singlet_profile import measure as source

HERE = Path(__file__).resolve().parent
SHOTS = 2**29
BANK_BUDGET = 512
TAIL = 0.01 / (2 * BANK_BUDGET)
SCALE = 1_000_000_000
PULSES = tuple(product((-1, 1), repeat=2))


def outward(bounds):
    return [floor(bounds[0] * SCALE), ceil(bounds[1] * SCALE)]


def count(label, chance):
    seed = int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    n = int(np.random.default_rng(seed).binomial(SHOTS, np.clip(chance, 0, 1)))
    lo = beta.ppf(TAIL, n, SHOTS - n + 1) if n else 0
    hi = beta.isf(TAIL, n + 1, SHOTS - n) if n < SHOTS else 1
    return {"hits": n, "probability_billionths": outward((lo, hi))}


def interval(bank):
    return np.array(bank["probability_billionths"]) / SCALE


def perimeter():
    """All words of the nine participating stocks; the tenth carries an upper."""
    words = []

    def enrol(prefix, left):
        if not any(left):
            words.append(tuple(prefix))
            return
        for i, n in enumerate(left):
            if n:
                left[i] -= 1
                enrol(prefix + [i + 1], left)
                left[i] += 1

    enrol([], [2, 2, 2, 1, 2])
    labels = np.array(words)
    assert len(labels) == 22680
    idx = {w: i for i, w in enumerate(words)}
    prefix = np.cumsum(np.array(CHARGE_THIRDS)[labels], axis=1)
    assert np.all(prefix[:, -1] == 0)
    swaps = []
    for j in range(8):
        moved = labels.copy()
        moved[:, [j, j + 1]] = moved[:, [j + 1, j]]
        swapped = np.array([idx[tuple(w)] for w in moved])
        assert np.array_equal(swapped[swapped], np.arange(len(words)))
        for a, b, f in set(zip(labels[:, j], labels[:, j + 1], prefix[:, j])):
            s = swap_term(int(a), int(b), int(f))
            assert (s.left, s.right, s.amplitude, s.flux) == (
                b,
                a,
                1,
                f - CHARGE_THIRDS[a] + CHARGE_THIRDS[b],
            )
        assert np.array_equal(
            prefix[swapped, j],
            prefix[:, j]
            - np.array(CHARGE_THIRDS)[labels[:, j]]
            + np.array(CHARGE_THIRDS)[labels[:, j + 1]],
        )
        swaps.append(swapped)
    target_exchange = 7 * eye(len(labels), format="csr")
    for swapped in swaps[:7]:
        target_exchange -= csr_matrix(
            (np.ones(len(words)), (swapped, np.arange(len(words)))),
            shape=target_exchange.shape,
        )
    # Route the stock at site 5 to site 7, use the native boundary pulse,
    # then undo the routing. In a closed word only the original sites 5 and 8 differ.
    routed = np.arange(len(words))
    for j in (5, 6, 7, 6, 5):
        routed = swaps[j][routed]
    direct = labels.copy()
    direct[:, [5, 8]] = direct[:, [8, 5]]
    assert np.array_equal(labels[routed], direct)
    return labels, idx, prefix, target_exchange / 2, routed, swaps[7]


@lru_cache(maxsize=2)
def registers(charged):
    return source.make_registers(charged)


def endpoint(charged, winding, idx):
    _, f, _, _, placed, lift, ilift, twice_exchange = registers(charged)
    h18 = 9 * twice_exchange + diags(((f + winding) ** 2).sum(axis=1), dtype=int)
    spectrum, vectors = eigh((lift.T @ h18 @ lift).toarray() / 18)
    cutoff = (12, 5) if winding and charged else (17, 10) if charged else (2, 1)
    metric = (ilift.T @ ilift).toarray().astype(int)
    integer_h = (ilift.T @ h18 @ ilift).toarray().astype(int)
    assert source.inertia_below(integer_h, metric, *cutoff) == 1
    native = lift @ vectors[:, 0]
    assert np.linalg.norm(h18 @ native / 18 - spectrum[0] * native) < 1e-10
    colours = sorted({tuple(w[:6]) for w in idx if w[6:] == (5, 5, 4)})
    assert len(colours) == 90
    whole = np.zeros(len(idx))
    for i, weak in enumerate(placed):
        for k, colours_word in enumerate(colours):
            colours_left = iter(colours_word)
            word = tuple(
                (4 if charged and j == weak[1] else 5)
                if j in weak
                else next(colours_left)
                for j in range(8)
            )
            whole[idx[word + ((5,) if charged else (4,))]] = native[i * 90 + k]
    start = np.tile(np.eye(5), (len(placed), 1)) / sqrt(len(placed))
    acceptance = np.mean((vectors[:, 0] @ start) ** 2)
    return (
        whole,
        float(spectrum[0]),
        cutoff,
        count(f"filter/{winding}/{charged}", acceptance),
    )


def angle_box(x, y):
    corners = [atan2(b, a) for a in x for b in y]
    assert max(corners) - min(corners) < pi
    return np.array([min(corners), max(corners)])


def cycle(label, first, second, double, dephase=False):
    # Each entry gives amplitudes conditional on the spectator's recorded label.
    # An unread branch tag replaces the square of a sum by the sum of squares.
    result = {}
    signed = np.zeros(2)
    for early, late in PULSES:
        amplitudes = (
            1j * early * first + 1j * late * second - early * late * double
        ) / 2
        p = sum(abs(amplitudes) ** 2) if dephase else abs(sum(amplitudes)) ** 2
        bank = count(f"{label}/{early}/{late}", p)
        result[f"{early},{late}"] = bank
        s = early * late
        signed += s * (interval(bank) if s > 0 else interval(bank)[::-1]) / 4
    return {
        "both_pulse_signs": result,
        "signed_probability_billionths": outward(signed),
    }, signed


def acquisition(winding, geometry):
    labels, idx, prefix, exchange, swap, plain_boundary = geometry
    initial, en, ncut, nbank = endpoint(False, winding, idx)
    final, ec, ccut, cbank = endpoint(True, winding, idx)
    w = initial @ final[swap]
    assert abs(w) > 0.005
    field = prefix + winding
    exterior = labels[:, -1]
    sectors = np.arange(1, 6)
    n_slot, c_slot = 3, 4
    # These native integer counters are on sharp exterior flux values even
    # though the material amplitudes on the internal sites fluctuate.
    counter_records = {}
    for name, vec, label in (("neutral", initial, 4), ("charged", final, 5)):
        assert np.all(vec[exterior != label] == 0)
        values = np.unique(field[exterior == label, 7])
        assert len(values) == 1
        counter_records[name] = {"field_thirds": int(values[0]), "copies": SHOTS}
    f_n = counter_records["neutral"]["field_thirds"]
    f_c = counter_records["charged"]["field_thirds"]
    measured_gap = (f_c**2 - f_n**2) / 18
    # The tenth owner holds the upper (zero charge). Moving the ninth stock
    # one site farther must write the intervening flux with the native full swap.
    for label in sectors:
        change = swap_term(int(label), 4, winding)
        assert change.flux == winding - CHARGE_THIRDS[label]
        assert np.all(field[exterior == label, 7] == change.flux)
    # Closing links without the companion see winding. All ten rim links count.
    # Swapping the two outside stocks replaces one background link by target flux.
    clock = count(f"hand/{winding}", sin(0.5) ** 2)
    booking = 2 * np.arcsin(np.sqrt(interval(clock)))
    plate_time = pi / (2 * measured_gap)
    subdivisions = ceil(plate_time)
    plate = count(f"plate-hand/{winding}", sin(plate_time / (2 * subdivisions)) ** 2)
    plate_angle = 2 * subdivisions * np.arcsin(np.sqrt(interval(plate))) * measured_gap
    plate_error = max(abs(plate_angle - pi / 2))
    arms = {}
    gaps = {}
    amplitude = None
    forecasts = {}
    for distance in (1, 2):
        external_work = (distance * field[:, 7] ** 2 + (3 - distance) * winding**2) / 18
        h = exchange + diags((field[:, :7] ** 2).sum(axis=1) / 18 + external_work)
        e_n = en + 3 * winding**2 / 18
        e_c = ec + (distance * (winding + 3) ** 2 + (3 - distance) * winding**2) / 18
        assert np.linalg.norm(h @ initial - e_n * initial) < 1e-10
        assert np.linalg.norm(h @ final - e_c * final) < 1e-10
        readings = {}
        for t in (0, 1, 2) if distance == 1 else (1,):
            armswap = (
                expm_multiply((-1j * t) * h, initial[swap]) if t else initial[swap]
            )
            untouched = expm_multiply((-1j * t) * h, initial) if t else initial
            # No energy filter or projection between the two exchange pulses.
            # For d=2, swap the exterior two sites before dwell and swap back at readout.
            outcomes = {}
            signed_signals = []
            # Set these bounds before drawing either held quadrature bank.
            held_test = distance == 2 or t == 2
            if held_test:
                gap_prior = gaps[1] + (distance - 1) * measured_gap
                phase_range = [
                    min(float(a * b * t) for a in gap_prior for b in booking),
                    max(float(a * b * t) for a in gap_prior for b in booking),
                ]
                forecasts[f"{distance}/{t}"] = {}

            for mark in (0, 1):
                phase = np.exp(-1j * mark * plate_time * field[:, 7] ** 2 / 18)
                mid = np.array(
                    [
                        np.vdot(
                            final[swap][exterior == s], (phase * armswap)[exterior == s]
                        )
                        for s in sectors
                    ]
                )
                first = np.zeros(5, complex)
                second = np.zeros(5, complex)
                first[c_slot] = (
                    w
                    * np.exp(-1j * e_c * t)
                    * np.exp(-1j * mark * plate_time * (winding + 3) ** 2 / 18)
                )
                second[n_slot] = (
                    w
                    * np.exp(-1j * e_n * t)
                    * np.exp(-1j * mark * plate_time * winding**2 / 18)
                )
                # Independent calculation: obtain both one-pulse paths directly by
                # projecting the full evolved words at the material counters.
                direct_first = np.vdot(final, phase * armswap)
                direct_second = np.vdot(final[swap], phase * untouched)
                assert (
                    abs(direct_first - sum(first)) < 2e-12
                    and abs(direct_second - sum(second)) < 2e-12
                )
                first[c_slot], second[n_slot] = direct_first, direct_second
                tag = f"cycle/{winding}/{distance}/{t}/{mark}"
                bank, sig = cycle(tag, first, second, mid)
                expected = 0.5 * w * w * cos((e_c - e_n) * t + mark * pi / 2)
                assert sig[0] < expected < sig[1]
                if held_test:
                    phase_bounds = np.array(phase_range) + (mark * plate_angle)
                    angles = list(phase_bounds)
                    angles += [
                        k * pi
                        for k in range(ceil(angles[0] / pi), floor(angles[1] / pi) + 1)
                    ]
                    possible = [a * cos(v) for a in amplitude for v in angles]
                    # Separate prediction for a fresh four-sign sampled contrast.
                    reading_pad = sqrt(log(2 * BANK_BUDGET / 0.01) / (8 * SHOTS))
                    band = [min(possible) - reading_pad, max(possible) + reading_pad]
                    central = sum(
                        u * v * bank["both_pulse_signs"][f"{u},{v}"]["hits"]
                        for u, v in PULSES
                    ) / (4 * SHOTS)
                    assert band[0] < central < band[1]
                    forecasts[f"{distance}/{t}"][str(mark)] = {
                        "mean_contrast_billionths": outward(
                            [min(possible), max(possible)]
                        ),
                        "fresh_contrast_billionths": outward(band),
                        "observed_contrast_billionths": round(central * SCALE),
                    }
                outcomes[str(mark)] = bank
                signed_signals.append(sig)
                if distance == 2 and t == 1 and mark == 0:
                    which, zero = cycle(tag + "/which", first, second, mid, True)
                    assert zero[0] < 0 < zero[1]
                    outcomes["which_spectator"] = which
            if t == 0:
                amplitude = signed_signals[0]
            if t == 1:
                x, y = signed_signals[0], -signed_signals[1][::-1]
                # The first plate contributes cos(theta+phi). Bound the quadrature
                # bias using the unit-vector norm and its amplitude from both readings.
                # ||(cos theta,-cos(theta+phi))|| >= 1-|phi-pi/2|.
                err = plate_error * sqrt(max(x * x) + max(y * y)) / (1 - plate_error)
                theta = angle_box(x, y + np.array([-err, err]))
                gap = np.array(
                    [
                        min(a / b for a in theta for b in booking),
                        max(a / b for a in theta for b in booking),
                    ]
                )
                # The two terminal passbands and positive local terms bound the
                # principal phase alias. No branch is chosen by the predicted gap.
                coarse = (
                    np.array([-ncut[0] / ncut[1], ccut[0] / ccut[1]])
                    + distance * measured_gap
                )
                bounds = [
                    min(a * b for a in coarse for b in booking),
                    max(a * b for a in coarse for b in booking),
                ]
                for k in (-1, 1):
                    other = theta + 2 * pi * k
                    assert other[1] < bounds[0] or other[0] > bounds[1]
                gaps[distance] = gap
                outcomes["whole_charged_minus_neutral_gap_billionths"] = outward(gap)
            readings[str(t)] = outcomes
        arms[str(distance)] = readings
    held = gaps[1] + measured_gap
    assert max(held[0], gaps[2][0]) < min(held[1], gaps[2][1])
    corrected = [gaps[d] - d * measured_gap for d in (1, 2)]
    assert max(corrected[0][0], corrected[1][0]) < min(corrected[0][1], corrected[1][1])
    for inferred in corrected:
        assert inferred[0] < ec - en < inferred[1]
        assert inferred[1] < 0 if winding == 0 else inferred[0] > 0
    return {
        "initial_and_final_internal_cutoffs": [ncut, ccut],
        "neutral_and_charged_calibration_pass_banks": [nbank, cbank],
        "spectator_field_counter_banks": counter_records,
        "boundary_and_routed_single_swap_transition_banks": {
            "outermost": count(
                f"select/{winding}/boundary", abs(initial @ final[plain_boundary]) ** 2
            ),
            "third_from_boundary": count(f"select/{winding}/routed", w * w),
        },
        "added_seam_work_charged_minus_neutral": f"{(winding + 3) ** 2 - winding**2}/18",
        "one_booking_dimer": clock,
        "plate_subdivisions": subdivisions,
        "one_plate_subdivision_dimer": plate,
        "spectroscopy": arms,
        "prospective_signed_contrasts": forecasts,
        "forecast_held_gap_billionths": outward(held),
        "target_charged_minus_neutral_from_one_two_billionths": [
            outward(x) for x in corrected
        ],
    }


def acquire(archive):
    enrolled = source.enrol(archive)
    rim = source.rings.TARGET
    complete = json.loads((source.rings.HERE / "closed-enrollment.json").read_bytes())
    closure = next(
        row
        for row in complete["oriented_gates_owner_peer_slots_rank_receipts_flux"]
        if row[:2] == [rim[-1], rim[0]]
    )
    enrolled.append(closure)
    geometry = perimeter()
    return {
        "release": "20261203-electric-seams-v1",
        "level": 202,
        "radius": 7904,
        "manifest_sha256": source.rings.MANIFEST,
        "target_and_companion_owners": source.rings.TARGET,
        "archived_oriented_gate_rows": enrolled,
        "dimer_owners": source.rings.REFERENCE[:2],
        "shots_per_sign": SHOTS,
        "simultaneous_count_budget": BANK_BUDGET,
        "winding_thirds": {str(b): acquisition(b, geometry) for b in (0, 1)},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = acquire(args.archive)
    target = HERE / "readings.json"
    if args.write:
        target.write_text(json.dumps(receipt, indent=2) + "\n")
    if args.verify:
        assert json.loads(target.read_text()) == json.loads(json.dumps(receipt))
    if not args.write and not args.verify:
        print(json.dumps(receipt, indent=2))
