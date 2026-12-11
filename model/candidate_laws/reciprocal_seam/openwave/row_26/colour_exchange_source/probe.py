"""Outcome laws for a released colour on the first enrolled ten-owner ring."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json
from math import comb, factorial
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
ENROLLMENT = LAW / "openwave/row_02/charged_recoil_grating/closed-enrollment.json"
NATIVE = HERE / "native.json"
MANIFEST = LAW / "runs/level202-r7904/manifest.json"
N = 10
WORDS = tuple(permutations(range(N), 2))  # (green home, blue home)
INDEX = {word: i for i, word in enumerate(WORDS)}
G, B = np.array(WORDS).T
LAUNCHES = (2, 3, 4, 5)
DWELLS = (0, 1, 2, 4, 8, 16)
SCALE = 10**12
DEGREE = 120


def input_record():
    manifest_raw = MANIFEST.read_bytes().replace(b"\r\n", b"\n")
    enrollment_raw = ENROLLMENT.read_bytes().replace(b"\r\n", b"\n")
    manifest = json.loads(manifest_raw)
    enrollment = json.loads(enrollment_raw)
    native = json.loads(NATIVE.read_bytes())
    digest = sha256(manifest_raw).hexdigest()
    assert digest == enrollment["manifest_sha256"] == native["manifest_sha256"]
    assert native["enrollment_sha256"] == sha256(enrollment_raw).hexdigest()
    assert digest == "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    gates = enrollment["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    ring = [a for a, *_ in gates[:N]]
    reference = [a for a, *_ in gates[N:2*N]]
    assert ring == native["ring"] and reference == native["compensator_ring"]
    assert len(set(ring + reference)) == 2*N
    for j, (a, b, _, _, rank, _, _, flux) in enumerate(gates[:N]):
        assert b == ring[(j+1) % N] and rank > 0 and flux == 0
    # Verify the full optical and material preparation on the same replica.
    # Field values on the sorted oriented edges are in thirds of one charge unit.
    stocks = dict(native["stocks_before_colour_assignment"])
    assert all(stocks[a] == 1 for a in ring)
    divergence = dict.fromkeys(stocks, Fraction())
    for (a, b), value in zip(native["edges"], native["initial_outward_thirds"], strict=True):
        f = Fraction(value)
        divergence[a] += f
        divergence[b] -= f
    assert divergence == {a: CHARGE_THIRDS[v] for a, v in stocks.items()}
    columns = native["ordered_colour_columns_op_in_out_amplitude_halves_coin_collar_delta"]
    swaps = [row for row in columns if row[0] == "exchange"]
    assert swaps == [["exchange", a, b, b, a, 2, None, None, 0]
                     for a in (1, 2, 3) for b in (1, 2, 3)]
    source = {k: native[k] for k in ("ring", "compensator_ring", "faces_receiver_launch",
              "edges", "stocks_before_colour_assignment", "initial_outward_thirds")}
    source_bytes = json.dumps(source, sort_keys=True, separators=(",", ":")).encode()
    return {
        "release": manifest["release"],
        "run": manifest["run"],
        "manifest_sha256": digest,
        "enrollment_sha256": native["enrollment_sha256"],
        "joint_collider_preparation_sha256": sha256(source_bytes).hexdigest(),
        "collider_commit": native["collider_commit"],
        "wasm_sha256": native["wasm_sha256"],
        "ordered_observers": ring,
    }


def native_bonds():
    """Image of each complete colour word under its dressed full exchange."""
    images = np.empty((N, len(WORDS)), dtype=int)
    for column, (g, b) in enumerate(WORDS):
        labels = [1]*N
        labels[g], labels[b] = 2, 3
        for j in range(N):
            p = (j+1) % N
            x, y = labels[j], labels[p]
            assert CHARGE_THIRDS[x] == CHARGE_THIRDS[y] == 1
            # The incoming field is arbitrary. Equal charges leave it intact.
            term = swap_term(x, y, 7)
            assert (term.amplitude, term.flux, term.collar) == (1, 7, None)
            after = labels[:]
            after[j], after[p] = term.left, term.right
            images[j, column] = INDEX[(after.index(2), after.index(3))]
    assert np.array_equal(np.take_along_axis(images, images, axis=1),
                          np.broadcast_to(np.arange(len(WORDS)), images.shape))
    return images


def twice_generator(images):
    eye = np.eye(len(WORDS), dtype=int)
    return sum(eye - eye[image] for image in images)


def initial_columns(launch):
    v = np.zeros((len(WORDS), 2), dtype=int)
    v[INDEX[(0, launch)], 0] = 1
    v[INDEX[(1, launch)], 1] = 1
    return v


def distances(x, y):
    return np.minimum((x-y) % N, (y-x) % N)


ANCHORED = np.minimum(distances(B, 0), distances(B, 1))
LIVE = distances(B, G)


def readers(launch):
    return {
        "mean_blue_hops_to_opening_bond": ANCHORED,
        "blue_on_opening_bond": ANCHORED == 0,
        "blue_at_launch": B == launch,
        "mean_blue_green_hops": LIVE,
        "blue_next_to_green": LIVE == 1,
    }


def source_meter(images, launch):
    columns = initial_columns(launch)
    result = {}
    for label, sign in (("plus", 1), ("minus", -1)):
        v = columns[:, 0] + sign*columns[:, 1]
        # v has squared norm two. Each bond's odd probability is
        # v.T (I-S) v / 4. Every entry below is in quarters of one gap.
        odds = [int(v @ (v - v[image])) for image in images]
        result[label] = {"bond_odd_quarters": odds, "ring_energy_quarters": sum(odds)}
    return result


def exact_onsets(twice, launch, max_degree=10):
    """First nonzero coefficients of the heavier-minus-lighter probabilities."""
    powers = [initial_columns(launch).astype(object)]
    for _ in range(max_degree):
        powers.append(twice @ powers[-1])
    masks = {**readers(launch), **{f"blue_at_{j}": B == j for j in range(N)}}
    found = {}
    # The two real opening columns imply an even time series. The initial
    # density difference is minus the sum of their two cross terms.
    for d in range(0, max_degree+1, 2):
        numerator = -2 * sum(
            (-1)**(d//2+j) * comb(d, j) * powers[j][:, 0] * powers[d-j][:, 1]
            for j in range(d+1)
        )
        for name, mask in masks.items():
            value = int(numerator @ mask)
            if value and name not in found:
                found[name] = [d, str(Fraction(value, 2**d * factorial(d)))]
    return found


def centered_powers(twice, columns):
    # Max degree of the word graph is four. Gershgorin gives 0 <= H <= 4I.
    # Subtracting 2I changes only a common phase.
    assert np.all(twice.sum(axis=1) == 0) and np.max(np.diag(twice)) <= 4
    assert np.max(twice - np.diag(np.diag(twice))) <= 0
    centered = twice - 4*np.eye(len(WORDS), dtype=int)
    powers = [columns.astype(object)]
    for _ in range(DEGREE):
        powers.append(centered @ powers[-1])
    return powers


def amplitude_numerators(powers, t):
    """Integer real/imaginary numerators of a matrix exponential polynomial."""
    den = 2**DEGREE * factorial(DEGREE)
    real = np.zeros(powers[0].shape, dtype=object)
    imag = np.zeros_like(real)
    power_factor = den
    for j, power in enumerate(powers):
        column = real if j % 2 == 0 else imag
        column += (1 if j % 4 in (0, 3) else -1) * power_factor * power
        if j < DEGREE:
            power_factor = power_factor * t // (2*(j+1))
    return real, imag, den


def picounits(numerator, denominator):
    """Nearest integer in units of 10^-12, with exact integer rounding."""
    return int((2*SCALE*numerator + denominator) // (2*denominator))


def dwell_record(real, imag, den, launch):
    denominator = 2*den**2
    p = {}
    record = {}
    for name, sign in (("plus", 1), ("minus", -1)):
        x = real[:, 0] + sign*real[:, 1]
        y = imag[:, 0] + sign*imag[:, 1]
        joint = x*x + y*y
        p[name] = joint
        record[name] = {
            "joint": [picounits(n, denominator) for n in joint],
            "blue": [picounits(sum(joint[B == j]), denominator) for j in range(N)],
        }
    difference = p["minus"] - p["plus"]
    record["odd_minus_even"] = {
        key: picounits(difference @ mask, denominator)
        for key, mask in readers(launch).items()
    }
    record["odd_minus_even"]["blue_total_variation"] = picounits(
        sum(abs(sum(difference[B == j])) for j in range(N)), 2*denominator
    )
    return record


def random_exchange_control(twice, launch, t):
    """Uniform Poisson full swaps, rate 1/2 at each of the same ten bonds."""
    # Every swap is a basis permutation. Diagonal pointer probabilities close
    # under dp/dt = -H p. Both signed preparations start on this same diagonal.
    column = initial_columns(launch).sum(axis=1).astype(object)
    den = 2**DEGREE * factorial(DEGREE)
    coeff = den
    summed = np.zeros_like(column)
    for j in range(DEGREE+1):
        summed += coeff * column
        if j < DEGREE:
            column = twice @ column
            coeff = -coeff * t // (2*(j+1))
    joint = [picounits(n, 2*den) for n in summed]
    return {
        "launch": launch, "dwell": t,
        "joint_both_preparations": joint,
        "blue_both_preparations": [picounits(sum(summed[B == j]), 2*den) for j in range(N)],
    }


def report():
    binding = input_record()
    images = native_bonds()
    twice = twice_generator(images)
    launches = {}
    powers = centered_powers(twice, np.hstack([initial_columns(k) for k in LAUNCHES]))
    for launch in LAUNCHES:
        launches[str(launch)] = {
            "source": source_meter(images, launch),
            "odd_minus_even_first_nonzero_degree_and_coefficient": exact_onsets(twice, launch),
            "dwell": {},
        }
    for t in DWELLS:
        real, imag, den = amplitude_numerators(powers, t)
        for i, launch in enumerate(LAUNCHES):
            pair = slice(2*i, 2*i+2)
            launches[str(launch)]["dwell"][str(t)] = dwell_record(
                real[:, pair], imag[:, pair], den, launch
            )
    # Park the source boundary contacts (9,0) and (1,2). All eight
    # remaining bonds, including the source bond, evolve at the native rate.
    shutter = twice_generator(np.delete(images, (1, 9), axis=0))
    shutter_powers = centered_powers(shutter, initial_columns(5))
    shutter_row = dwell_record(*amplitude_numerators(shutter_powers, 4), 5)
    assert shutter_row["plus"]["blue"] == shutter_row["minus"]["blue"]
    return {
        "input": binding,
        "joint_word_order": "lexicographic (green, blue), indices 0..9, skipping equal indices",
        "numeric_scale": SCALE,
        "taylor_degree": DEGREE,
        "amplitude_norm_error_at_longest_dwell_less_than": "1.65e-19",
        "launch_by_ring_index": launches,
        "shutter_control_launch_5_dwell_4_blue": shutter_row["plus"]["blue"],
        "shutter_control_closed_bond_indices": [1, 9],
        "poisson_full_exchange_control": random_exchange_control(twice, 5, 4),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    value = report()
    path = HERE / "probe.json"
    if args.write:
        path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    elif value != json.loads(path.read_bytes()):
        raise SystemExit("Material release differs from probe.json.")
    else:
        print("Verified the source weighing, complete outcome laws and exact onsets.")
