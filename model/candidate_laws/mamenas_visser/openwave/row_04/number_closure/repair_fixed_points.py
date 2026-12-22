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
from model.executable_model import carrier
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
    from model.experiments.mamenas_visser_formation.dynamic_slice import SCHEME, SHOTS, source_words
    from model.experiments.mamenas_visser_formation.lss202_records import SCHEMA

    folder = HERE.parents[1] / "submission_readiness/new_material/archive_data"
    raw = (folder / "center.records.json").read_bytes()
    digest = sha256(raw).hexdigest()
    manifest = {}
    for line in (folder / "archive.sha256").read_text().splitlines():
        checksum, name = line.split("  ", 1)
        if (name in manifest or len(checksum) != 64
                or any(c not in "0123456789abcdef" for c in checksum)):
            raise ValueError("Invalid center evidence manifest")
        manifest[name] = checksum
    clock_bytes = (folder / "center.clock.json").read_bytes()
    clock_digest = sha256(clock_bytes).hexdigest()
    if digest != manifest["center.records.json"] or clock_digest != manifest["center.clock.json"]:
        raise ValueError("Changed public center evidence")
    archive = json.loads(raw)
    owner, = archive["owners"]
    clock = json.loads(clock_bytes)
    run = archive["run"]
    if (run["schema"] != SCHEMA or run["draw_scheme"] != SCHEME or SHOTS != 8
            or type(run["level"]) is not int or run["level"] != 202
            or type(run["sweeps"]) is not int or run["sweeps"] != 1000
            or run["arm"] != "native"):
        raise ValueError("Center records use a different formation protocol")
    address = owner["owner"]
    if (type(address) is not str or not address.isascii() or not address.isdecimal()
            or str(int(address)) != address or address != run["center"]
            or not 0 <= int(address) < 20 * 4**run["level"]):
        raise ValueError("Center records identify a different owner")
    if (type(owner["sector_word"]) is not int or not 0 <= owner["sector_word"] < 4096
            or owner["sector_word"] != int(source_words(run["level"], (int(address),), run["arm"])[0])):
        raise ValueError("Center word differs from its formation preparation")
    array_hashes = run["records_sha256"]
    if set(array_hashes) != {"click_words", "owner_bytes", "sign_banks", "words"}:
        raise ValueError("Incomplete center source identity")
    for checksum in (*array_hashes.values(), run["topology_digest"], clock["independent_reference_sha256"]):
        if (type(checksum) is not str or len(checksum) != 64
                or any(c not in "0123456789abcdef" for c in checksum)):
            raise ValueError("Invalid center source checksum")
    if (clock["owner"] != address or type(clock["sector_word"]) is not int
            or clock["sector_word"] != owner["sector_word"]
            or clock["source_array_hashes"] != array_hashes
            or clock["topology_digest"] != run["topology_digest"]):
        raise ValueError("Unmatched center clock and sign banks")
    if (type(clock["internal_banks"]) is not int or clock["internal_banks"] != 30 * run["sweeps"]
            or type(clock["reader_bits_replayed"]) is not int
            or clock["reader_bits_replayed"] != 24 * run["sweeps"]):
        raise ValueError("Incomplete center clock provenance")
    gateways = sorted(clock["gateways"], key=lambda g: g["slot"])
    if (len(carrier.CELL_SEAMS) != 30 or [g["slot"] for g in gateways] != [0, 1, 2]
            or any(type(g["slot"]) is not int for g in gateways)
            or any(type(g[k]) is not int or not 0 <= g[k] < 12
                   for g in gateways for k in ("center_port", "peer_port"))
            or len({g["center_port"] for g in gateways}) != 3
            or any(type(g["compared_banks"]) is not int or g["compared_banks"] != run["sweeps"]
                   for g in gateways)):
        raise ValueError("Incomplete center contact table")
    pairs = list(carrier.CELL_SEAMS) + [(g["center_port"], g["peer_port"]) for g in gateways]
    by_slot = Counter()
    histogram = [Counter(), Counter()]
    for sweep, record in enumerate(owner["history"], 1):
        banks = record["sign_banks"]
        if type(record["sweep"]) is not int or record["sweep"] != sweep or len(banks) != 33:
            raise ValueError("Missing center booking")
        for slot, bank in enumerate(banks):
            if type(bank) is not int or not 0 <= bank < 256:
                raise ValueError("Invalid eight-shot bank")
            raw_count = bank.bit_count()
            by_slot[slot, raw_count] += 1
            histogram[int(slot >= 30)][min(raw_count, 4)] += 1
    if len(owner["history"]) != run["sweeps"] or sum(by_slot.values()) != 33 * run["sweeps"]:
        raise ValueError("Incomplete sphere center history")
    for slot, count in by_slot:
        edge = pairs[slot]
        for u, v in (edge, edge[::-1]) if slot >= 30 else (edge,):
            ops = law.pair_kraus(formation_operators(u, v, count, shots=SHOTS))
            for i, j in product(range(2), repeat=2):
                support = np.kron(law.SECTORS[i], law.SECTORS[j])
                returned = law.channel(ops, support / 9)
                certify(pair_reads(returned, support))
                close(returned, support / 9)
    return {"source_sha256": digest, "clock_source_sha256": clock_digest, "recorded_word": owner["sector_word"],
            "sweeps": len(owner["history"]), "squared_contrast_menu": ["0", "1/2", "1", "3/2", "2"],
            "internal_bookings": [histogram[0][i] for i in range(5)],
            "gateway_bookings": [histogram[1][i] for i in range(5)]}


def repair_calibration(record, catalogue):
    repair = record["repair"]
    opposite = repair["opposite_sectors"]
    outcomes = opposite["paired_sector_records_after"]
    shots = record["shots_per_cohort"]
    if shots != 200000 or len(outcomes) != 4:
        raise ValueError("Original repair stock enrollment changed")
    for row, (left, right) in zip(outcomes, product(("first", "second"), repeat=2), strict=True):
        expected = int((left, right) == ("first", "second"))
        if (row["left"], row["right"], row["born_probability"], row["count"]) != (
                left, right, expected, expected * shots):
            raise ValueError("Original ordered-sector calibration changed")
    after = opposite["after"]["swap_records"]
    close([after[k]["born_probability"] for k in ("aa", "bb", "ab")], [2/3, 2/3, 1/2])
    close(opposite["exact_phi"], [2/3, 2/3, 1/6])
    close(repair["cell_mean_phi_after_each_sweep"], [1/9] * 9)
    reverse = catalogue["position_transfer"]
    reverse_shots = catalogue["shots_per_bank"]
    if (reverse_shots != 65536 or reverse["ordered_seam"] != list(carrier.EMITTER_SEAM["cell"])
            or reverse["launch_word"] != "10" or reverse["mamenas_visser_contrast_squared"] != "2/3"):
        raise ValueError("Reversed source preparation changed")
    expected_reverse = {
        word: {"probability": int(word == "10"), "count": reverse_shots * int(word == "10")}
        for word in ("00", "01", "10", "11")
    }
    if reverse["mamenas_visser_record"] != expected_reverse:
        raise ValueError("Reversed source comparison changed")
    return shots


def run():
    shots = repair_calibration(json.loads(REPAIR.read_bytes()), json.loads(CATALOGUE.read_bytes()))

    if len(EDGES) != 60:
        raise ValueError("Cell seam coverage changed")
    # First five bookings of the existing repair sweep each use a fresh neighbor.
    edges = carrier.cell().seams
    if (set(edges) != set(law.LABELLING) or carrier.EMITTER_SEAM["cell"] != (0, 1)
            or edges[:5] != [(0, 1), (0, 5), (0, 7), (0, 10), (0, 11)]):
        raise ValueError("Original five-contact repair prefix changed")
    confidence_loss = 5**2 * 9 * -expm1(log(.01) / shots)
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

    sphere_bytes = SPHERE.read_bytes()
    data = json.loads(gzip.decompress(sphere_bytes))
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
            "sphere_formation_sha256": sha256(sphere_bytes).hexdigest(),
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
