"""Bind the active particle catalogue to its acquisition and test a local electric-energy tally."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import sqlite3

from cryptography.hazmat.primitives.serialization import load_pem_public_key

HERE = Path(__file__).resolve().parent
RER = next(p for p in HERE.parents if (p / "model/executable_model").is_dir())
ROOT = RER.parent
RELEASE = "20261203-electric-seams-v1"
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
PLAYER = ROOT / "large-defect-collider/docs/LSS/data"
RS = RER / "model/candidate_laws/reciprocal_seam"
PIN = "0a2e88c82e4d651ae5b2332672e9f70f6df8afe364c39a319f9a9f92c3f318f0"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def metadata(run):
    work = ARCHIVE / "audits" / (run + "-defect-catalogue")
    source = ARCHIVE / run / "manifest.json"
    cat = work / "catalogue/catalogue.json"
    assay = work / "assays/lepton-triple.json"
    discovery = work / "discovery.json"
    key_path = work / "discovery-public-key.pem"
    assert digest(key_path) == PIN
    key = load_pem_public_key(key_path.read_bytes())
    for item in (discovery, assay):
        key.verify(item.with_suffix(".ed25519").read_bytes(), item.read_bytes())
    index_path = PLAYER / "excitations" / (run + ".json")
    index = json.loads(index_path.read_bytes())
    assert digest(index_path) == digest(
        RS / "openwave/flux_settling_20261203/excitation_catalogue" / index_path.name
    )
    d, a, manifest, catalogue = (
        json.loads(p.read_bytes()) for p in (discovery, assay, source, cat)
    )
    for receipt in (d, a, manifest, catalogue, index):
        assert (receipt["run"], receipt["release"]) == (run, RELEASE)
    assert (
        d["native_manifest_sha256"]
        == a["native_manifest_sha256"]
        == index["native_manifest_sha256"]
        == digest(source)
    )
    assert a["catalogue_sha256"] == index["catalogue_sha256"] == digest(cat)
    assert index["lepton_assay_sha256"] == digest(assay) and index[
        "discovery_sha256"
    ] == digest(discovery)
    if run == "level202-r7904":
        # Player copy adds a CDN products_base field to the mounted version.
        published = json.loads((PLAYER / "catalogue/catalogue.json").read_bytes())
        for name in (
            "parts",
            "meta",
            "fields",
            "source_hashes",
            "missing_measurements",
        ):
            assert published[name] == catalogue[name], name
    return (
        {
            "manifest_sha256": digest(source),
            "catalogue_sha256": digest(cat),
            "index_sha256": digest(index_path),
            "reporting": index["reporting_owners"],
            "structural_classes": len(index["classes"]),
            "boundary_truncated": index["coverage"][
                "boundary_truncated_components_in_signed_seam_census"
            ],
            "counts": index["totals"],
            "contours": {
                k: v["deliveries"] for k, v in index["contour_outcomes"].items()
            },
            "missing_fields": catalogue["missing_measurements"],
        },
        catalogue,
        cat.parent,
    )


def energy_shard(directory, part, seek_witness):
    compressed = (directory / part["file"]).read_bytes()
    assert sha256(compressed).hexdigest() == part["compressed_sha256"]
    expanded = gzip.decompress(compressed)
    assert sha256(expanded).hexdigest() == part["sha256"]
    with sqlite3.connect(":memory:") as db:
        db.deserialize(expanded)
        db.row_factory = sqlite3.Row
        tally = {}
        polarity = Counter()
        transfers = 0
        for s in db.execute("SELECT * FROM seams"):
            predicted = (
                s["first_settled_charge_thirds"] - s["first_initial_charge_thirds"]
            )
            measured = s["first_primary_flux_thirds"]
            assert predicted == measured == -s["second_primary_flux_thirds"]
            assert (
                measured
                == s["second_initial_charge_thirds"] - s["second_settled_charge_thirds"]
            )
            assert measured in (-3, 0, 3)
            transfers += measured != 0
            marks = tally.setdefault(s["component_id"], [0, 0, 0])
            marks[0] += 1
            marks[1] += predicted != 0
            marks[2] += measured**2
            polarity[measured] += 1
        count = 0
        for f in db.execute("SELECT * FROM footprints"):
            n, changed, square = tally[f["component_id"]]
            assert n == f["edges"] == f["site_work_gaps"]
            assert changed == f["moving_primary_seams"] and square == 9 * changed
            assert f["endpoint_load_entropy_change_nats"] == -math.log(2)
            prob = f["positive_marked_seams"] / n
            assert math.isclose(
                f["ordered_seam_load_entropy_change_nats"],
                sum(t * math.log(t) for t in (prob, 1 - prob) if t),
                abs_tol=1e-14,
            )
            count += 1
        assert count == len(tally) == part["count"]
        result = {
            "shard": part["file"],
            "expanded_sha256": part["sha256"],
            "footprints": count,
            "strict_links": sum(polarity.values()),
            "nonzero_links": transfers,
            "primary_flux_thirds": dict(sorted(polarity.items())),
            "multi_link_footprints": sum(v[0] > 1 for v in tally.values()),
        }
        if seek_witness:
            result["same_cost_control"] = witness(db)
    return result


def witness(db):
    statement = """SELECT f.component_id,f.class_id,f.site_work_gaps,f.bond_work_half_gaps,
      f.endpoint_load_entropy_change_nats, f.ordered_seam_load_entropy_change_nats, f.information_bits,
      f.empirical_signed_entropy_nats, f.topology_status, d.source_offset,d.partner_offset,d.receiver_offset,
      d.source_row,d.partner_row,d.receiver_row,d.formation_rank,d.source_seam_slot,d.corrected_active,
      s.first_initial_charge_thirds,s.first_settled_charge_thirds,s.first_primary_flux_thirds,
      s.second_primary_flux_thirds,s.second_slot, t.outcome,t.receiver_star_sum
      FROM footprints f JOIN seams s USING(component_id)
      JOIN deliveries d ON d.component_id=f.component_id AND d.source_offset=s.first_offset
      AND d.partner_offset=s.second_offset
      JOIN transport t ON t.component_id=f.component_id AND t.receiver_offset=d.receiver_offset
      WHERE f.edges=1 AND f.readout_group='lower_only' AND d.active_axis='Z'
      AND d.corrected_active=0 AND s.first_settled_charge_thirds=-3 ORDER BY f.component_id"""
    rows = [dict(row) for row in db.execute(statement)]
    pool = [
        r
        for r in rows
        if r["bond_work_half_gaps"] == 1 and r["topology_status"] == "screen_compared"
    ]
    keys = (
        "class_id",
        "site_work_gaps",
        "bond_work_half_gaps",
        "endpoint_load_entropy_change_nats",
        "ordered_seam_load_entropy_change_nats",
        "information_bits",
        "empirical_signed_entropy_nats",
        "first_settled_charge_thirds",
        "corrected_active",
    )
    assert len({tuple(r[k] for k in keys) for r in pool}) == 1
    cases = []
    material = ARCHIVE / "level202-r7904/material"
    for target in (-3, 0):
        r = next(r for r in pool if r["first_primary_flux_thirds"] == target)
        for row, slot, flux, offset in (
            (r["source_row"], r["source_seam_slot"], target, r["source_offset"]),
            (r["partner_row"], r["second_slot"], -target, r["partner_offset"]),
        ):
            with (material / "keys.u64").open("rb") as f:
                f.seek(8 * row)
                assert int.from_bytes(f.read(8), "little") == offset
            with (material / "electric.i8").open("rb") as f:
                f.seek(8 * row)
                native = [
                    int.from_bytes(bytes([n]), "little", signed=True) for n in f.read(8)
                ]
            assert native[slot] == flux
            if row == r["source_row"]:
                assert native[5:7] == [
                    r["first_initial_charge_thirds"],
                    r["first_settled_charge_thirds"],
                ]
        cases.append(r)
    return {
        "eligible": len(rows),
        "matched": len(pool),
        "common": {k: pool[0][k] for k in keys},
        "observed_flux_counts": dict(
            sorted(Counter(r["first_primary_flux_thirds"] for r in pool).items())
        ),
        "examples": cases,
    }


def run():
    result = {"release": RELEASE, "runs": {}}
    for run_id in ("level202-r2582", "level202-r3000", "level202-r7904"):
        summary, catalogue, directory = metadata(run_id)
        result["runs"][run_id] = summary
    parts = catalogue["parts"]
    result["largest_first_and_last_parts"] = [
        energy_shard(directory, parts[0], True),
        energy_shard(directory, parts[-1], False),
    ]
    return result


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--verify", action="store_true")
    out = HERE / "receipt.json"
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.parse_args().verify:
        assert out.read_text() == report
        print("Verified release metadata, native energy readouts and held groups.")
    else:
        out.write_text(report)
