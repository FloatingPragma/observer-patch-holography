"""Coincident electric cuts and alternating charge on one eight-owner singlet."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags

from ...row_14.neutral_singlet_profile import measure as profile

HERE = Path(__file__).resolve().parent
TRIALS = 1 << 23
# One simultaneous Hoeffding allowance for at most 32 independent mean readings,
# including the tiny variation from snapping at most 28 categorical weights.
EPS = sqrt(log(6400) / (2 * TRIALS)) + 1e-10
MILLION = 10**6


def interval(x):
    return [floor(MILLION * x[0]), ceil(MILLION * x[1])]


def counts(label, outcomes, probabilities):
    words, identifiers = np.unique(outcomes, axis=0, return_inverse=True)
    weights = np.bincount(identifiers, weights=probabilities)
    grid = np.rint(weights * 2**40).astype(np.int64)
    assert grid.sum() > 0 and len(grid) <= 28
    p = grid / grid.sum()
    assert np.abs(weights - p).sum() < 1e-10
    seed = int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    n = np.random.default_rng(seed).multinomial(TRIALS, p)
    return {"gate_words": words.tolist(), "counts": n.tolist()}


def frequency(bank, predicate):
    return (
        sum(
            n
            for w, n in zip(bank["gate_words"], bank["counts"], strict=True)
            if predicate(w)
        )
        / TRIALS
    )


def bank_range(rate):
    return interval((max(0, rate - EPS), min(1, rate + EPS)))


def triplet_readings():
    results = set()
    for placement in product(range(3), repeat=3):
        cuts = [0, 0, 0]
        for address, charge in zip(placement, (2, -1, -1), strict=True):
            cuts[address] += charge
        results.add(tuple(cuts))
    return results


def acquire_target(registers):
    _, field, _, _, _, lift, _, exchange = registers
    h = 9 * exchange + diags((field**2).sum(axis=1), dtype=int)
    hs = (lift.T @ h @ lift).toarray() / 18
    energy, vec = eigh(hs, subset_by_index=(0, 1))
    assert energy[0] < 2 < energy[1]
    ground = lift @ vec[:, 0]
    assert np.linalg.norm(h @ ground - 18 * energy[0] * ground) < 1e-10
    return ground**2


def read(label, fields, material, weights):
    left, middle, right = fields[:, 2], fields[:, 4] - fields[:, 2], -fields[:, 4]
    raw = {}
    for name, meter in (("left", left), ("centre", middle), ("right", right)):
        raw[name] = counts(label + "/" + name, meter[:, None], weights)
    lb = frequency(raw["left"], lambda w: w[0] == 3)
    rb = frequency(raw["right"], lambda w: w[0] == 3)
    both = frequency(raw["centre"], lambda w: w[0] == -6)
    # The primary data of the held bank are the two same-copy seam readings.
    raw["joint_seams"] = counts(label + "/two_seams", fields[:, [2, 4]], weights)
    allowed = triplet_readings()
    forbidden = frequency(
        raw["joint_seams"], lambda w: (w[0], w[1] - w[0], -w[1]) not in allowed
    )
    looks_like = frequency(
        raw["joint_seams"], lambda w: (w[0], w[1] - w[0], -w[1]) == (-1, 2, -1)
    )
    forecast = lb + rb - both
    assert abs(forbidden - forecast) <= 4 * EPS
    assert np.all(
        np.array(
            [tuple(u) not in allowed for u in zip(left, middle, right, strict=True)]
        )
        == ((left == 3) | (right == 3))
    )
    assert np.array_equal((left == 3) & (right == 3), middle == -6)

    # Read the seven commuting seam counters on one copy and retain the full words.
    # The material meter uses independent copies and counts only the relative parity
    # of the two weak-stock addresses. It never uses those seam reads as input.
    raw["all_seams"] = counts(label + "/all_seams", fields, weights)
    signs = np.array([1, -1] * 4)
    alternating = 2 * fields @ signs[:-1]
    assert np.array_equal(material @ signs, alternating)
    if not set(np.unique(alternating)) <= {-8, 0, 8}:
        raise ValueError("Unexpected alternating electric reading")
    alt = frequency(
        raw["all_seams"],
        lambda w: abs(2 * sum(a * b for a, b in zip(w, signs[:-1], strict=True))) > 4,
    )
    same_parity = np.abs((material == -3) @ signs) == 2
    raw["material_parity"] = counts(
        label + "/material", same_parity.astype(int)[:, None], weights
    )
    second = frequency(raw["material_parity"], lambda w: w == [1])
    assert abs(alt - second) <= 2 * EPS
    return {
        "raw_banks": raw,
        "centre_two_thirds_each_outer_minus_third_millionths": bank_range(looks_like),
        "forbidden_from_single_cuts_population_millionths": interval(
            (max(0, forecast - 3 * EPS), min(1, forecast + 3 * EPS))
        ),
        "forbidden_held_count_fraction_forecast_millionths": interval(
            (max(0, forecast - 4 * EPS), min(1, forecast + 4 * EPS))
        ),
        "forbidden_joint_cut_millionths": bank_range(forbidden),
        "alternating_exceeds_triplet_millionths": bank_range(alt),
        "same_parity_material_millionths": bank_range(second),
    }


def acquire(archive):
    gates = profile.enrol(archive)
    registers = profile.make_registers()
    material, field = registers[:2]
    weights = acquire_target(registers)
    # A sharp, equal-inventory preparation puts a lower at each end and the six
    # colours in between. Each branch of the colour singlet has these same cut words.
    placements, lift = registers[4:6]
    start = 5 * placements.index((0, 7))
    columns = lift[:, start : start + 5]
    ref = np.asarray(columns.multiply(columns).sum(axis=1)).ravel() / 5
    assert np.isclose(ref.sum(), 1)
    control = read("grouped-reference", field, material, ref)
    assert control["forbidden_joint_cut_millionths"][0] == 0
    assert control["centre_two_thirds_each_outer_minus_third_millionths"][1] == MILLION
    target = read("filtered-singlet", field, material, weights)
    assert target["forbidden_joint_cut_millionths"][0] > 0
    assert target["alternating_exceeds_triplet_millionths"][0] > 0
    return {
        "release": "20261203-electric-seams-v1",
        "level": 202,
        "manifest_sha256": profile.rings.MANIFEST,
        "owners": profile.SOURCE,
        "signed_gate_records": gates,
        "shots_per_bank": TRIALS,
        "allowed_three_bin_point_charge_words": sorted(map(list, triplet_readings())),
        "grouped_reference": control,
        "lowest_singlet": target,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = acquire(args.archive)
    dest = HERE / "readings.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(dest.read_text()):
        raise ValueError("The charge-aperture receipt differs")
    for label in ("lowest_singlet", "grouped_reference"):
        print(label, {k: v for k, v in result[label].items() if k != "raw_banks"})
