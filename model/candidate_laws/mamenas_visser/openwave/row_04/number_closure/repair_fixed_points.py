"""Reconstruct the tracial repair benchmark, its free fixed points and joint-purity control."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
from math import expm1, log
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reference import operators as formation_operators
from ..orbital_line.acquire import spectrum

HERE = Path(__file__).resolve().parent
MODEL = HERE.parents[4]
REPAIR = MODEL / "experiments/mamenas_visser/results.json"
CATALOGUE = MODEL / "experiments/mamenas_visser_defect_catalogue/catalogue.json"
SPHERE = HERE.parent / "sphere_coincidence/formation.json.gz"
EDGES = sorted(set(law.LABELLING) | {(b, a) for a, b in law.LABELLING})


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-12)


def pair_reads(rho, support):
    """Return the ordered-sector probability and two-copy joint SWAP plus probability."""
    return (law.probability(rho, support), (1 + np.trace(rho @ rho).real) / 2)


def certify(reads):
    close(reads, (1, 5 / 9))


def center_settings():
    """Exercise the actual eight-shot setting menu, including reciprocal gateway orders."""
    folder = HERE.parents[1] / "submission_readiness/new_material/archive_data"
    raw = (folder / "center.records.json").read_bytes()
    digest = sha256(raw).hexdigest()
    manifest = dict(line.split("  ")[::-1] for line in (folder / "archive.sha256").read_text().splitlines())
    clock_bytes = (folder / "center.clock.json").read_bytes()
    if digest != manifest["center.records.json"] or sha256(clock_bytes).hexdigest() != manifest["center.clock.json"]:
        raise ValueError("Changed public center evidence")
    archive = json.loads(raw)
    owner, = archive["owners"]
    clock = json.loads(clock_bytes)
    if (clock["owner"] != owner["owner"] or clock["sector_word"] != owner["sector_word"]
            or clock["source_array_hashes"] != archive["run"]["records_sha256"]):
        raise ValueError("Unmatched center clock and sign banks")
    gateways = sorted(clock["gateways"], key=lambda g: g["slot"])
    if len(law.LABELLING) != 30 or [g["slot"] for g in gateways] != [0, 1, 2]:
        raise ValueError("Incomplete center contact table")
    pairs = list(law.LABELLING) + [(g["center_port"], g["peer_port"]) for g in gateways]
    by_slot = Counter()
    histogram = [Counter(), Counter()]
    for sweep, record in enumerate(owner["history"], 1):
        banks = record["sign_banks"]
        if record["sweep"] != sweep or len(banks) != 33:
            raise ValueError("Missing center booking")
        for slot, bank in enumerate(banks):
            if type(bank) is not int or not 0 <= bank < 256:
                raise ValueError("Invalid eight-shot bank")
            raw_count = bank.bit_count()
            by_slot[slot, raw_count] += 1
            histogram[int(slot >= 30)][min(raw_count, 4)] += 1
    if len(owner["history"]) != 1000 or sum(by_slot.values()) != 33000:
        raise ValueError("Incomplete sphere center history")
    for slot, count in by_slot:
        edge = pairs[slot]
        for u, v in (edge, edge[::-1]) if slot >= 30 else (edge,):
            ops = law.pair_kraus(formation_operators(u, v, count, shots=8))
            for i, j in product(range(2), repeat=2):
                support = np.kron(law.SECTORS[i], law.SECTORS[j])
                certify(pair_reads(law.channel(ops, support / 9), support))
    return {"source_sha256": digest, "recorded_word": owner["sector_word"],
            "sweeps": len(owner["history"]), "squared_contrast_menu": ["0", "1/2", "1", "3/2", "2"],
            "internal_bookings": [histogram[0][i] for i in range(5)],
            "gateway_bookings": [histogram[1][i] for i in range(5)]}


def run():
    repair = json.loads(REPAIR.read_bytes())["repair"]
    opposite = repair["opposite_sectors"]
    outcomes = opposite["paired_sector_records_after"]
    if [(r["left"], r["right"], r["count"]) for r in outcomes] != [
        ("first", "first", 0), ("first", "second", 200000),
        ("second", "first", 0), ("second", "second", 0)
    ]:
        raise ValueError("Original repair stock enrollment changed")
    after = opposite["after"]["swap_records"]
    close([after[k]["born_probability"] for k in ("aa", "bb", "ab")], [2/3, 2/3, 1/2])
    close(opposite["exact_phi"], [2/3, 2/3, 1/6])
    close(repair["cell_mean_phi_after_each_sweep"], [1/9] * 9)
    reverse = json.loads(CATALOGUE.read_bytes())["position_transfer"]
    if reverse["launch_word"] != "10" or reverse["mamenas_visser_record"]["10"]["count"] != 65536:
        raise ValueError("Reversed source comparison changed")

    if len(EDGES) != 60:
        raise ValueError("Cell seam coverage changed")
    # First five bookings of the existing repair sweep each use a fresh neighbor.
    edges = sorted({tuple(sorted(e)) for e in EDGES})
    if edges[:5] != [(0, 1), (0, 5), (0, 7), (0, 10), (0, 11)]:
        raise ValueError("Original five-contact repair prefix changed")
    confidence_loss = 5**2 * 9 * -expm1(log(.01) / 200000)
    checked = 0
    for edge in EDGES:
        close(spectrum(edge)["native"], [0, 1])
        for i, j in product(range(2), repeat=2):
            left, right = law.SECTORS[i] / 3, law.SECTORS[j] / 3
            phi = law.mismatch(left, right)
            close(phi, 0 if i == j else 2 / 3)
            support = np.kron(law.SECTORS[i], law.SECTORS[j])
            pair = np.kron(left, right)
            ops = law.seam_kraus(edge, np.sqrt(phi))
            returned = law.channel(law.pair_kraus(ops), pair)
            certify(pair_reads(returned, support))
            close(returned, pair)
            exchanged = law.exchange_control(ops, pair, .25)
            close(pair_reads(exchanged, support)[0], 1 if i == j else .75)
            checked += 1

    # A trace-preserving measure-and-prepare service on 01. Mix its three
    # correlated orbital outcomes: both local marginals are still tracial.
    joint = sum(np.diag(np.eye(36)[6 * k + 3 + k]) for k in range(3)) / 3
    a, b = law.marginals(joint)
    close(a, law.SECTORS[0] / 3)
    close(b, law.SECTORS[1] / 3)
    control = pair_reads(joint, np.kron(law.SECTORS[0], law.SECTORS[1]))
    close(control, (1, 2 / 3))

    data = json.loads(gzip.decompress(SPHERE.read_bytes()))
    census = {}
    for level, region in data["levels"].items():
        words = region["initial_words"]
        if len(words) != 4096 or any(type(w) is not int or not 0 <= w < 4096 for w in words):
            raise ValueError("Incomplete sphere source window")
        counts = Counter(w.bit_count() for w in words)
        census[level] = {"words": len(words), "by_mark_count": [counts[i] for i in range(13)]}
    if set(census) != {"12", "13"}:
        raise ValueError("Missing source window")
    # Boundary of every nonconstant sharp word yields its exact mean mismatch.
    boundaries = Counter()
    for word in range(4096):
        boundary = sum(((word >> u) ^ (word >> v)) & 1 for u, v in edges)
        boundaries[boundary] += 1
    return {"checked_seam_and_stock_settings": checked, "words": sum(boundaries.values()),
            "fresh_contacts": [list(edge) for edge in edges[:5]],
            "fixed_contrast_five_contact_loss_upper_99": round(confidence_loss, 12),
            "word_census_by_disagreeing_edges": {str(b): n for b, n in sorted(boundaries.items())},
            "sphere_words_used_to_prepare_tracial_stocks": census, "level_202_center": center_settings(),
            "native_joint_swap_plus": "5/9", "correlated_control_joint_swap_plus": "2/3",
            "mixed_pair_wrong_address_quarter_exchange": "1/4"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    target = HERE / "repair_fixed_points.json"
    if args.write:
        target.write_bytes(result.encode())
    elif result != target.read_text(encoding="utf-8"):
        raise SystemExit("Tracial repair receipt differs from the native calculation")
    print("Verified all 240 tracial pair tests, 4096 words and both sphere windows.")
