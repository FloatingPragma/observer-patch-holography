"""Test one declared static de Sitter area reader on the complete named journals."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, pairwise
import json
from math import sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
COSMOLOGY = HERE.parents[1] / "cosmology"
RELEASE = "20261203-electric-seams-v1"
RUNS = ("level13", "level202-r7904")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checked_json(path, expected):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == expected, f"Digest differs for {path}")
    return json.loads(data)


def version_counts(archive, run, pin, provenance):
    manifest_path = archive / pin["manifest"]
    manifest = checked_json(manifest_path, pin["manifest_sha256"])
    require(manifest["release"] == RELEASE and manifest["run"] == run
            and manifest["seed"] == pin["seed"] and manifest["electric_sha256"] == pin["electric_sha256"]
            and all(manifest[kernel] == provenance[kernel] for kernel in
                    ("native_kernel_sha256", "electric_kernel_sha256")),
            "Different native or electric preparation")

    def read(relative):
        return checked_json(archive / relative, manifest["files"][relative]["sha256"])

    receipt = read(manifest["receipt"])
    indexed_journal = manifest["files"][manifest["journal"]]["sha256"]
    require(receipt["release"] == RELEASE and receipt["base_seed"] == pin["seed"]
            and receipt["journal_file_sha256"] == indexed_journal
            and receipt["closure_certified"] == manifest["closure_certified"],
            "Different named receiver journal")
    directory = f"api/{run}"
    last = manifest["last_exact_version"]
    if run == "level13":
        index_name = f"{directory}/bands.json"
        index = read(index_name)
        require(index["release"] == RELEASE and index["source_sha256"] == indexed_journal,
                "Banded counts cite a different source journal")
        width = index["rows_per_band"]
        counts = []
        for first in range(0, last + 1, width):
            path = f"{directory}/band-{first // width:05d}.json"
            band = read(path)
            require(band["first"] == first and len(band["counts"]) == min(width, last + 1 - first),
                    f"Discontinuous version index at {path}")
            counts.extend(band["counts"])
    else:
        index_name = f"{directory}/versions.json"
        index = read(index_name)
        require(index["original_archive_sha256"] == indexed_journal and index["offsets"][0] == 0,
                "Indexed counts cite a different source journal")
        counts = [right - left for left, right in pairwise(index["offsets"])]
    require(index["observer"] == receipt["observer_native_address"]
            and index["last_exact_version"] == receipt["last_exact_version"] == last
            and index["seal_version"] == receipt.get("seal_version")
            and index["origin_count"] == receipt["origin_count"] == manifest["origin_count"] == sum(counts)
            and len(counts) == last + 1 and counts[0] == 1 and min(counts) > 0,
            "Indexed arrivals disagree with the run scope")
    return counts, {
        "manifest_sha256": pin["manifest_sha256"],
        "journal_sha256_cited_by_index": indexed_journal,
        "index": index_name,
        "index_sha256": manifest["files"][index_name]["sha256"],
        "receiver": index["observer"],
        "seed": pin["seed"],
        "last_exact_version": last,
        "seal_version": receipt.get("seal_version"),
        "first_halo_version": receipt["first_halo_version"],
        "known_origins": sum(counts),
    }


def sign(value):
    return (value > 0) - (value < 0)


def third_waist_sign(first, double, quadruple):
    """Compare the held third count to the predicted waist exactly, without square root rounding."""
    radical_term = 4 * quadruple * (double - first)
    constant = quadruple * ((first - double) ** 2 + 4 * first * double) - 4 * double * first ** 2
    if constant < 0:
        return -1
    return sign(constant ** 2 - radical_term ** 2 * first * double)


def concavity_sign(first, middle, last):
    """Return the sign of 2 sqrt(middle) - sqrt(first) - sqrt(last)."""
    constant = 4 * middle - first - last
    if constant < 0:
        return -1
    return sign(constant ** 2 - 4 * first * last)


def equal_step_check(cumulative, spacing):
    results = {"convex": 0, "linear": 0, "concave": 0}
    for first, middle, last in zip(cumulative, cumulative[spacing:], cumulative[2 * spacing:]):
        category = ("convex", "linear", "concave")[concavity_sign(first, middle, last) + 1]
        results[category] += 1
    return results


def audit_counts(counts, run):
    cumulative = list(accumulate(counts))
    last = len(cumulative) - 1
    doubles = {label: 0 for label in ("less_than_fourfold", "exactly_fourfold", "more_than_fourfold")}
    triples = {label: 0 for label in ("inadmissible_pair", "third_below_prediction", "exact_match",
                                     "third_above_prediction")}
    pair_starts = []
    for start in range(1, last // 2 + 1):
        first, double = cumulative[start], cumulative[2 * start]
        relation = ("less_than_fourfold", "exactly_fourfold", "more_than_fourfold")[sign(double - 4 * first) + 1]
        doubles[relation] += 1
        if double < 4 * first:
            pair_starts.append(start)
        if 4 * start <= last:
            quadruple = cumulative[4 * start]
            if double >= 4 * first or quadruple >= 4 * double:
                triples["inadmissible_pair"] += 1
            else:
                category = ("third_below_prediction", "exact_match", "third_above_prediction")[
                    third_waist_sign(first, double, quadruple) + 1]
                triples[category] += 1
    step = 10_000 if run == "level13" else 1
    first, double, quadruple = (cumulative[step * factor] for factor in (1, 2, 4))
    require(double < 4 * first and quadruple < 4 * double, "Expected two individually admissible waist pairs")
    ratio = sqrt(double / first)
    predicted = 4 * double / (1 + 2 * ratio - ratio ** 2) ** 2
    early, middle, late = (cumulative[v] for v in (0, 1024, 2048))
    require(concavity_sign(early, middle, late) < 0, "Missing offset-independent convex witness")
    return {
        "distinct_origins_includes_home": True,
        "doubled_origin_counts": doubles,
        "first_and_last_less_than_fourfold_start": [pair_starts[0], pair_starts[-1]],
        "triple_duration_counts": triples,
        "held_third_waist": {
            "versions": [step, 2 * step, 4 * step], "origin_counts": [first, double, quadruple],
            "two_separate_pairs_allow_finite_horizons": True,
            "predicted_third_count": round(predicted, 6),
            "observed_fractional_difference": round(quadruple / predicted - 1, 10),
        },
        "sqrt_count_concavity_all_equal_steps": {
            str(spacing): equal_step_check(cumulative, spacing) for spacing in (1, 16, 64, 256, 1024)},
        "clock_origin_independent_1024_version_witness": {
            "versions": [0, 1024, 2048], "origin_counts": [early, middle, late],
            "second_to_first_sqrt_count_increment": round(
                (sqrt(late) - sqrt(middle)) / (sqrt(middle) - sqrt(early)), 10),
        },
    }


def run_audit(archive):
    provenance = json.loads((COSMOLOGY / "provenance.json").read_text())
    published = json.loads((COSMOLOGY / "arrivals.json").read_text())
    require(provenance["release"] == published["release"] == RELEASE,
            "Research checkout pins a different release")
    # Independent reference: apply the tanh doubling law twice with rational radii.
    radii = [Fraction(1, 4)]
    for _ in range(2):
        radii.append(2 * radii[-1] / (1 + radii[-1] ** 2))
    areas = [radial ** 2 for radial in radii]
    require(third_waist_sign(*areas) == 0, "Held-area prediction fails on a known static control")
    require(third_waist_sign(areas[0], areas[1], areas[2] * Fraction(99, 100)) < 0
            and third_waist_sign(areas[0], areas[1], areas[2] * Fraction(101, 100)) > 0,
            "Held-area prediction fails perturbed controls")
    output = {}
    for run in RUNS:
        counts, receipt = version_counts(archive, run, provenance["runs"][run], provenance)
        require(counts == published["runs"][run], "Manifest indexes disagree with the independent replay")
        output[run] = {**receipt, **audit_counts(counts, run)}
    return {
        "release": RELEASE,
        "native_and_electric_kernel_sha256": [provenance["native_kernel_sha256"], provenance["electric_kernel_sha256"]],
        "tested_reader": "Proper waist area proportional to cumulative known origins. Proper duration "
                         "proportional to journal version. Concavity also allows a constant clock origin offset.",
        "indexed_arrivals_match_independent_replay": True,
        "static_control_waist_area_fractions": [str(a) for a in areas],
        "runs": output,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run_audit(args.archive)
    if args.verify:
        require(result == json.loads((HERE / "waist-series.json").read_text()), "Replay differs")
    else:
        print(json.dumps(result, indent=2))
