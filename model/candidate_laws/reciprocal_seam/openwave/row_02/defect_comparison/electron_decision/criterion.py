"""Weigh two independently converted strict births on one Level 202 material chart."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
from math import log, sqrt
from pathlib import Path
import struct

import numpy as np


SOURCE = 1431127786
FOOTPRINT = 4293383343
SHOTS_PER_SEAM = 131072
SEED = 4293383343
THIS = Path(__file__).resolve()
ROOT = next(p for p in THIS.parents if (p / "model/candidate_laws").is_dir())
DEFAULT_DATA = ROOT.parent / "large-defect-collider/docs/LSS/data"
OFFICIAL = "https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def address_rows(data, offsets, registry):
    board = registry["boards"]["l202"]
    record = board["descriptorDownload"]
    packed = (data / record["file"]).read_bytes()
    assert sha(packed) == record["sha256"]
    raw = gzip.decompress(packed)
    assert sha(raw) == board["descriptorsSHA256"]
    types = {"<u8": "Q", "u1": "B", "i1": "b", "<u2": "H"}
    fields = registry["descriptorFields"]
    layout = struct.Struct("<" + "".join(types[k] for _, k in fields))
    assert layout.size == registry["bytesPerDescriptor"]
    rows = [dict(zip((f for f, _ in fields), row))
            for row in layout.iter_unpack(raw) if row[0] in offsets and row[1] in offsets]
    return sorted(rows, key=lambda row: row["source"])


def product(left, right):
    assert {k[0] for k in left}.isdisjoint(k[0] for k in right)
    return {tuple(sorted((a, b))): x*y for (a,), x in left.items()
            for (b,), y in right.items()}


def certify_compact_space(cells, gateways, internal, frames):
    """Projectors on disjoint cells extend by zero across every meeting mouth."""
    adjacency = np.zeros((12, 12), dtype=np.int64)
    for a, b in internal:
        adjacency[a, b] = adjacency[b, a] = 1
    rank = {}
    for frame in frames:
        q = np.asarray(frame["projector_numerators"], dtype=np.int64)
        d = frame["projector_denominator"]
        mouths = frame["mouths_by_slot"]
        assert np.array_equal(q.T, q) and np.array_equal(q @ q, d*q)
        assert np.array_equal(adjacency @ q, -q) and not q[mouths, :].any()
        assert int(q.trace()) == 2*d
        rank[tuple(mouths)] = 2
    assert all(p in cells[i]["mouths"] and q in cells[j]["mouths"] for i, p, j, q in gateways)
    return sum(rank[tuple(cell["mouths"])] for cell in cells)


def swapped(sites, a, b):
    if (a in sites) == (b in sites):
        return sites
    return tuple(sorted(b if s == a else a if s == b else s for s in sites))


def survey(wave, seams):
    """Every edge acts on the entire unordered stock configuration, including double occupation of an edge."""
    norm = sum(x*x for x in wave.values())
    doubled = Counter()
    probabilities = []
    for edge in seams:
        overlap = 0
        for sites, amplitude in wave.items():
            image = swapped(sites, *edge)
            overlap += amplitude * wave.get(image, 0)
            doubled[sites] += amplitude
            doubled[image] -= amplitude
        probabilities.append(Fraction(norm - overlap, 2*norm))
    mean = sum(probabilities)
    assert Fraction(sum(wave[s]*doubled[s] for s in wave), 2*norm) == mean
    variance = Fraction(sum(x*x for x in doubled.values()), 4*norm) - mean*mean
    return probabilities, mean, variance


def preparation(row, cells, index, frames, internal):
    si, pi = index[row["source"]], index[row["partner"]]
    cell = cells[si]
    frame = frames[row["source_frame"]]
    mouth, target, other = (row[k] for k in ("source_gateway", "source_target", "partner_gateway"))
    assert row["predicate_mask"] == 511
    assert frame["mouths_by_slot"] == cell["mouths"]
    assert cell["mouths"][row["source_slot"]] == mouth
    assert cells[pi]["mouths"][row["partner_slot"]] == other
    assert tuple(sorted((mouth, target))) in internal
    q = frame["projector_numerators"]
    denominator = frame["projector_denominator"]
    assert all(r[mouth] == 0 for r in q)
    assert 3*sum(r[target]**2 for r in q) == denominator**2
    ray = {(12*si+j,): r[target] for j, r in enumerate(q) if r[target]}
    pair = {(12*si+mouth,): 1, (12*pi+other,): -1}
    return ray, pair, {
        "footprint": row["record"], "source": row["source"], "partner": row["partner"],
        "strict_rank": row["rank"], "birth_sign": row["birth_sign"],
        "source_gateway": mouth, "partner_gateway": other, "swap_destination": target,
        "source_cell_hops_from_first": cell["ring"],
        "accepted_integer_amplitudes_by_local_port": {str(s[0] % 12): v for s, v in ray.items()},
        "unaltered_birth_source_compact_probability": "0",
        "swapped_source_compact_probability_per_birth": "1/6",
    }


def run(data):
    names = ["compact-cells.json", "compact-exchange-audit.json", "catalogue-birth-coverage.json"]
    inputs = {n: (data / n).read_bytes() for n in names}
    packet, audit, registry = (json.loads(inputs[n]) for n in names)
    fixture = next(c for c in packet["cases"] if c["board"] == "l202" and c["id"] == FOOTPRINT)
    cells = fixture["cells"]
    index = {s["offset"]: k for k, s in enumerate(cells)}
    rows = address_rows(data, index, registry)
    a = next(r for r in rows if r["source"] == SOURCE)
    # Choose a genuinely distinct archived footprint before looking at any energy.
    b = next(r for r in rows if r["record"] != FOOTPRINT
             and {r["source"], r["partner"]}.isdisjoint((a["source"], a["partner"])))
    internal = {tuple(edge) for edge in packet["internal"]}
    assert internal == {tuple(edge) for edge in audit["edges"]}
    compact_rank = certify_compact_space(cells, fixture["gateways"], internal, audit["frames"])
    seams = [(12*k+i, 12*k+j) for k in range(len(cells)) for i, j in sorted(internal)]
    seams += [(12*k+i, 12*l+j) for k, i, l, j in fixture["gateways"]]
    aa, untreated_a, source_a = preparation(a, cells, index, audit["frames"], internal)
    bb, untreated_b, source_b = preparation(b, cells, index, audit["frames"], internal)
    left, right = ({k: 1} for k in untreated_a)
    first_edge = tuple(sorted((next(iter(left))[0], next(iter(right))[0])))
    assert first_edge in {tuple(sorted(e)) for e in seams}
    waves = {
        "upper_blank": {(): 1}, "converted_A": aa, "converted_B": bb,
        "converted_A_and_B": product(aa, bb),
        "untreated_A": untreated_a, "untreated_B": untreated_b,
        "untreated_A_and_B": product(untreated_a, untreated_b),
        "adjacent_left": left, "adjacent_right": right, "adjacent_both": product(left, right),
    }
    rng = np.random.Generator(np.random.PCG64(SEED))
    # Distribution-free simultaneous intervals even for seams with zero observed clicks.
    allowance = sqrt(len(seams)*log(2*len(waves)/0.01)/(2*SHOTS_PER_SEAM))
    records = {}
    for name, wave in waves.items():
        rates, mean, variance = survey(wave, seams)
        counts = rng.binomial(SHOTS_PER_SEAM, [float(p) for p in rates])
        estimate = int(sum(counts)) / SHOTS_PER_SEAM
        records[name] = {
            "down_stocks": len(next(iter(wave))), "exact_exchange_mean": str(mean),
            "exact_exchange_variance": str(variance), "seams_with_nonzero_probability": sum(p>0 for p in rates),
            "total_simulated_antisymmetric_records": int(sum(counts)),
            "nonzero_clicks_by_seam_index": {str(i): int(n) for i, n in enumerate(counts) if n},
            "survey_exchange_units": estimate,
            "simultaneous_99pct_interval": [max(0.0, estimate-allowance), estimate+allowance],
        }
    def difference(both, first, second):
        return (Fraction(records[both]["exact_exchange_mean"])
                - Fraction(records[first]["exact_exchange_mean"])
                - Fraction(records[second]["exact_exchange_mean"])
                + Fraction(records["upper_blank"]["exact_exchange_mean"]))
    residual = difference("converted_A_and_B", "converted_A", "converted_B")
    adjacent = difference("adjacent_both", "adjacent_left", "adjacent_right")
    assert residual == 0 and adjacent == -1
    def measured_contrast(both, first, second):
        value = (records[both]["survey_exchange_units"] - records[first]["survey_exchange_units"]
                 - records[second]["survey_exchange_units"] + records["upper_blank"]["survey_exchange_units"])
        return {"measured": value, "simultaneous_99pct_interval": [value-4*allowance, value+4*allowance]}
    separated_reading = measured_contrast("converted_A_and_B", "converted_A", "converted_B")
    adjacent_reading = measured_contrast("adjacent_both", "adjacent_left", "adjacent_right")
    assert [(records[k]["exact_exchange_mean"], records[k]["exact_exchange_variance"])
            for k in ("converted_A", "converted_B", "converted_A_and_B")] == [("3","0"),("3","0"),("6","0")]
    assert records["untreated_A"]["exact_exchange_variance"] == "5/4"
    return {
        "schema": "reciprocal-seam.two-strict-source-exchange-benchmark/v1",
        "sources": [source_a, source_b], "cells": len(cells),
        "physical_material_ports": 12*len(cells), "joined_seams": len(seams),
        "single_stock_cell_compact_subspace_dimension": compact_rank,
        "untreated_birth_probability_in_these_modes_at_every_free_exposure": "0",
        "seam_order": "Cell-index order, lexicographic internal seams, then the fixture gateway order.",
        "replica_protocol": "Two independent strict writes at archived mouths, all other stocks weak-upper, collars blank. One inward swap per source and a local compact yes on each. Reopen every chart seam with equal homogeneous exposure.",
        "double_yes_probability_per_independent_pair_of_births": "1/36",
        "observation": "Measure (I-SWAP)/2 separately on each seam on fresh preparations of the complete arm. The joint arm carries two stocks on the same interacting graph.",
        "trials_per_seam_per_arm": SHOTS_PER_SEAM, "seed": SEED,
        "uncertainty": "Hoeffding for the sum of independent bounded seam readings with a Bonferroni union over arms.",
        "arms": records,
        "separated_mixed_difference_units": str(residual), "adjacent_control_mixed_difference_units": str(adjacent),
        "separated_mixed_difference_reading": separated_reading, "adjacent_control_mixed_difference_reading": adjacent_reading,
        "conditional_anchor_keV_per_exchange_unit": "511/3",
        "conditional_two_copy_prediction_keV": 1022,
        "ordinary_native_formation_rest_energy_keV": None,
        "ordinary_native_formation_electron_identification": None,
        "domain": "All-time localization and additivity hold on the accepted homogeneous weak-upper material preparation. Compact admission of either untouched birth under this generator has probability zero at all exposures. The archive's unmodified primary repair schedule has no such inward swap, compact projector, or equal-time survey of all chart seams in this experiment.",
        "criterion_url": OFFICIAL + "/MODELS.md#simplest-test-per-criterion",
        "review_url": OFFICIAL + "/openwave/xperiments/m10_oph/research/findings/m10_2_maintainer_review.md#5-the-three-rows",
        "inputs_sha256": {n: sha(v) for n,v in inputs.items()},
        "level_202_archive_sha256": registry["boards"]["l202"]["descriptorDownload"]["sha256"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    receipt = json.dumps(run(options.data), indent=2, sort_keys=True) + "\n"
    store = THIS.with_suffix(".json")
    if options.verify:
        if receipt != store.read_text():
            raise SystemExit("Published two-source exchange evidence differs.")
        print("Two independent converted sources, joint energy and adjacent control verified.")
    else:
        store.write_text(receipt)
