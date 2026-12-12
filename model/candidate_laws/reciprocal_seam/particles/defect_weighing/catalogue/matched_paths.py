"""Compare distinct two-seam footprints with the same work and receiver readings."""

import argparse
from collections import Counter
import json
import sqlite3

from register import HERE, database, metadata

RUN = "level202-r7904"
SELECTION = """
SELECT f.component_id, f.class_id, f.site_work_gaps, f.bond_work_half_gaps,
       d.source_offset, d.partner_offset, d.receiver_offset, d.source_seam_slot,
       d.source_route_slot, d.receiver_slot, t.outcome
FROM footprints f JOIN deliveries d USING(component_id)
JOIN transport t USING(component_id, receiver_offset)
WHERE f.edges=2 AND f.shape='path_with_internal_face_sum'
  AND f.third_receipts=1 AND f.tested_deliveries=1
  AND d.active_axis='Z' AND d.corrected_active=0
ORDER BY f.component_id
"""


def measure(db, row):
    pairs = db.execute(
        """SELECT first_offset, second_offset, first_slot, second_slot,
                  first_initial_charge_thirds, first_settled_charge_thirds,
                  second_initial_charge_thirds, second_settled_charge_thirds,
                  first_primary_flux_thirds, second_primary_flux_thirds,
                  bond_work_half_gaps
           FROM seams WHERE component_id=? ORDER BY first_offset, first_slot""",
        (row["component_id"],),
    ).fetchall()
    assert len(pairs) == row["site_work_gaps"] == 2
    assert sum(s["bond_work_half_gaps"] for s in pairs) == row["bond_work_half_gaps"]
    issuer = []
    for seam in pairs:
        q = seam["first_primary_flux_thirds"]
        assert q in (-3, 0, 3) and q == -seam["second_primary_flux_thirds"]
        for end, peer, delta in (("first", "second", q), ("second", "first", -q)):
            settled = seam[end + "_settled_charge_thirds"]
            assert settled - seam[end + "_initial_charge_thirds"] == delta
            if seam[end + "_offset"] == row["source_offset"]:
                assert seam[peer + "_offset"] == row["partner_offset"]
                assert seam[end + "_slot"] == row["source_seam_slot"]
                issuer.append(settled)
    assert len(issuer) == 1
    return dict(
        row,
        sharp_issuer_thirds=issuer[0],
        seams=list(map(dict, pairs)),
        strict_field_energy=sum(s["first_primary_flux_thirds"] ** 2 for s in pairs) / 18,
        whole_rest_mass=None,
    )


def compare():
    source, catalogue, directory = metadata(RUN)
    part = catalogue["parts"][0]
    with database(directory, part) as db:
        db.row_factory = sqlite3.Row
        readings = [measure(db, row) for row in db.execute(SELECTION)]
    assert {(r["class_id"], r["bond_work_half_gaps"]) for r in readings} == {(2, 3)}
    counts = Counter(r["strict_field_energy"] for r in readings)
    assert counts == {0: 2, 0.5: 4, 1: 1}
    matched = [
        r for r in readings if r["sharp_issuer_thirds"] == -3 and r["outcome"] == "shared_only"
    ]
    assert sorted(r["strict_field_energy"] for r in matched) == [0, 0.5, 1]
    return dict(
        run=RUN,
        release=catalogue["release"],
        run_manifest_sha256=source["manifest_sha256"],
        catalogue_sha256=source["catalogue_sha256"],
        detail_sha256=part["sha256"],
        detail_footprints=part["count"],
        address_base=catalogue["meta"]["boards"][0]["address_base"],
        selection="Two-seam interior-mark paths, one delivery with complete contour coverage and lower Z",
        selection_count=len(readings),
        matching_issuer_and_contour=sorted(matched, key=lambda r: r["strict_field_energy"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "matched_paths.json"
    rendered = json.dumps(compare(), indent=2) + "\n"
    if args.verify:
        assert path.read_text() == rendered
    else:
        path.write_text(rendered)
    print("Verified three matched paths with electric contributions of 0, 1/2 and 1.")
