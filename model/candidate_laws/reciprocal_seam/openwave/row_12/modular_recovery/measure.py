"""Compare a weak-calibrated material modular score with an electric witness on booked cuts."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import log
from pathlib import Path
from tempfile import TemporaryDirectory

from ..closed_components.measure import (
    MANIFESTS,
    RELEASE,
    download,
    fetch_inputs,
    require,
    sharp_basis,
)

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def material_reference(weights):
    """Affine calibration uses U = 0 and L = -1. A colour-symmetric reference gives each colour c."""
    red, green, blue, upper, lower = weights
    colour = Fraction(red + green + blue, 3)
    if 0 in (colour, upper, lower):
        return {"faithful": False, "colour_prediction": None, "exact_third": None}
    exact = (red + green + blue) ** 3 * lower == 27 * upper**4
    # Deposited integer counts specify the result exactly. The decimal is only for display.
    pred = -log(upper / colour) / log(upper / lower) if upper != lower else None
    return {
        "faithful": True,
        "weight_per_colour_after_permutation_average": str(colour),
        "colour_prediction": None if pred is None else round(pred, 9),
        "exact_third": exact if pred is not None else None,
    }


def sphere_reference(archive, name):
    m, files = fetch_inputs(archive, name)
    shot = json.loads(files["electric-summary.json"])["shot"]
    # From the electric summary take only the shot identifier used by the PREPARATION.
    # Each address contributes once; a coordinate chart or electric score never decides membership.
    rows = files["rows.u8"]
    require(len(rows) == 48 * m["owners"], "Wrong owner count")
    singles = [a for a in range(m["owners"]) if rows[48 * a] == 1]
    stock = Counter(sharp_basis(1, a, m["seed"], shot) for a in singles)
    weights = [stock[t] for t in range(1, 6)]
    return {
        "manifest_sha256": MANIFESTS[name],
        "owners": m["owners"],
        "seed": m["seed"],
        "shot": shot,
        "singles": len(singles),
        "sharp_stock_counts": weights,
        **material_reference(weights),
    }


def weak_unit():
    gates = read(HERE.parent / "vacant_receiver/gates.json")
    readings = Counter()
    for _, _, _, _, near, far in gates["banks"]["weak_unit"]:
        require(near == -far and near != -128, "Weak faces disagree")
        readings[near] += 1
    require(len(readings) == 2 and max(readings) == 0, "Unresolved weak unit")
    return gates["manifest_sha256"], abs(min(readings)), dict(sorted(readings.items()))


def compare_witness(pulses, keep):
    """Eight equally weighted cards per stock: true sign, retention coin and fair blank guess."""
    cards = list(product((-1, 1), range(2), (-1, 1)))
    good = Counter()
    reconstructed = Counter()
    measured = [Fraction(0) for _ in range(5)]
    crossed = [Fraction(0) for _ in range(5)]
    for x, retention, fair_guess in cards:
        y = x if retention < keep else fair_guess
        good[x, x] += 1
        reconstructed[x, y] += 1
        for i, flux in enumerate(pulses[x]):
            measured[i] += x * flux / len(cards)
            crossed[i] += y * flux / len(cards)
    mismatch = Fraction(
        sum(n for (x, y), n in reconstructed.items() if x != y), len(cards)
    )
    keys = good.keys() | reconstructed.keys()
    tv = Fraction(sum(abs(good[k] - reconstructed[k]) for k in keys), 2 * len(cards))
    require(mismatch == tv == Fraction(2 - keep, 4), "Different joint error")
    # K_agree = -log(3/8); K_disagree = -log(1/8); the difference is log(3).
    exact_K_change = Fraction(
        sum(good[x, y] - reconstructed[x, y] for x, y in keys if x != y), len(cards)
    )
    require(exact_K_change == -tv, "Modular TV inequality fails to saturate")
    require(
        all(c == (1 - 2 * tv) * m for c, m in zip(crossed, measured)),
        "Wrong signed correlation",
    )
    weak = -crossed[4]
    return {
        "retention": str(Fraction(keep, 2)),
        "mismatch_and_TV": str(tv),
        "ideal_minus_recovered_modular_score_in_log3_units": str(exact_K_change),
        "weak_correlations_U_L": [str(x) for x in crossed[3:]],
        "colour_correlation": str(crossed[0]),
        "colour_over_weak_from_correlations": str(crossed[0] / weak) if weak else None,
    }


def run(archive):
    native_path = HERE / "transfers.json"
    native = read(native_path)
    manifest, unit, bank = weak_unit()
    require(
        native["manifest_sha256"] == manifest and native["release"] == RELEASE,
        "Wrong cut",
    )
    native_pulses = None
    for row in native["native_rings"]:
        pulses = {
            int(x): [Fraction(v, unit) for v in vs]
            for x, vs in row["pulses_thirds"].items()
        }
        require(
            all(v[0] == v[1] == v[2] for v in pulses.values()),
            "Colour permutation failed",
        )
        require(native_pulses is None or native_pulses == pulses, "Two rings disagree")
        native_pulses = pulses
    # Change only the charge per net unit of colour custody. Receivers and weak gain stay fixed.
    # 1/6 needs a finer electric counter; 0,2/3,1 are on the released raw-unit lattice.
    arms = {}
    for q in [Fraction(0), Fraction(1, 6), Fraction(1, 3), Fraction(2, 3), Fraction(1)]:
        pulses = {
            x: [
                v + (q - native_pulses[1][0]) * int(i < 3) * x for i, v in enumerate(vs)
            ]
            for x, vs in native_pulses.items()
        }
        arms[str(q)] = {
            "registered_native": pulses == native_pulses,
            "whole_word_forward_in_weak_units": str(sum(pulses[1])),
            "whole_word_reverse_in_weak_units": str(sum(pulses[-1])),
            "witness": [compare_witness(pulses, keep) for keep in (0, 1, 2)],
        }
    controls = {}
    for label, weights in {
        "uniform_loading_reference": [1, 1, 1, 1, 1],
        "planted_one_third": [16, 16, 16, 8, 1],
        "planted_zero": [8, 8, 8, 8, 1],
        "planted_two_thirds": [32, 32, 32, 8, 1],
    }.items():
        controls[label] = {"sharp_stock_counts": weights, **material_reference(weights)}
    require(
        controls["planted_one_third"]["exact_third"] is True
        and controls["planted_zero"]["exact_third"] is False
        and controls["planted_two_thirds"]["exact_third"] is False
        and controls["uniform_loading_reference"]["exact_third"] is None,
        "Controls do not distinguish references",
    )
    return {
        "release": RELEASE,
        "protocol_sha256": digest(HERE / "PROTOCOL.md"),
        "native_transfers_sha256": digest(native_path),
        "weak_bank_sha256": digest(HERE.parent / "vacant_receiver/gates.json"),
        "weak_unit_raw": unit,
        "weak_bank_counts": {str(k): n for k, n in bank.items()},
        "stock_order": ["colour 1", "colour 2", "colour 3", "upper weak", "lower weak"],
        "material_references": {
            name: sphere_reference(archive, name) for name in MANIFESTS
        },
        "reference_controls": controls,
        "electric_and_witness_arms": arms,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    origin = parser.add_mutually_exclusive_group(required=True)
    origin.add_argument("--archive", type=Path, help="release observations directory")
    origin.add_argument(
        "--download", action="store_true", help="fetch the four complete small spheres"
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        archive = args.archive or Path(temp)
        if args.download:
            download(archive)
        receipt = run(archive)
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2) + "\n")
    else:
        require(read(path) == receipt, "Deposited readings differ")
    for name, ref in receipt["material_references"].items():
        print(
            name,
            ref["sharp_stock_counts"],
            ref["colour_prediction"],
            ref["exact_third"],
        )
