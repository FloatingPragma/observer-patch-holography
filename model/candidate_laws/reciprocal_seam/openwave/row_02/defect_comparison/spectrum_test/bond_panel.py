"""Freeze a fit and a held-out weight prediction using existing Level 202 receipts."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

from ..candidate_identifiability.audit import checked, records, route
from ..catalogue import CATALOGUE_SHA, FAMILIES, fetch_checked

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
SETTINGS = (
    "seam_sign", "chart", "trial", "active_axis", "partner_axis",
    "source_seam_slot", "source_route_slot", "receiver_slot",
    "raw_active", "raw_partner", "corrected_active", "corrected_partner", "incoming_byte",
)


def prepare(cache):
    work_name = "l202-work-entropy.csv.gz"
    summary = json.loads((DATA / "l202-work-entropy.json").read_text())
    work_sha = summary["sha256_of_per_footprint_csv_gz"]
    work = {}
    for row in records(checked(DATA / work_name, work_sha)):
        if row["shape"] == "single_seam_dipole" and tuple(row[k] for k in
                ("edges", "site_work_gaps", "third_receipts", "lower_z", "upper_z")) == ("1", "1", "1", "1", "0"):
            component = int(row["component_id"])
            if component in work:
                raise ValueError("Duplicate work record")
            work[component] = (int(row["bond_work_half_gaps"]), 2 * int(row["positive_marked_seams"]) - 1)

    manifest_path = fetch_checked(cache / "catalogue.json", FAMILIES + "catalogue.json", CATALOGUE_SHA)
    name = "l202-receipts.csv.gz"
    spec = json.loads(manifest_path.read_text())["files"][name]
    if spec["sha256"] != summary["verified_inputs_sha256"][name]:
        raise ValueError("Receipt release differs from work calibration")
    groups = defaultdict(dict)
    selected_count = 0
    for row in records(fetch_checked(cache / name, spec["url"], spec["sha256"])):
        address = route(row)
        if address[0] not in work or row["partner_axis"] != "Z":
            continue
        payout, sign = work[address[0]]
        if (row["active_axis"], row["corrected_active"], int(row["seam_sign"])) != ("Z", "0", sign):
            raise ValueError("Source work and original signed receipt disagree")
        settings = tuple(row[k] for k in SETTINGS)
        by_payout = groups[settings]
        if payout not in by_payout or address < by_payout[payout]:
            by_payout[payout] = address
        selected_count += 1

    # The smallest design for an affine prediction has two fit points and one
    # holdout. Choose the widest interval; break ties by lowest catalogue IDs.
    panels = []
    for signature, by_payout in groups.items():
        if len(by_payout) < 3:
            continue
        low, high = min(by_payout), max(by_payout)
        for middle in sorted(by_payout.keys() - {low, high}):
            payouts = (low, middle, high)
            addresses = tuple(by_payout[p] for p in payouts)
            panels.append((low-high, tuple(sorted(addresses)), signature, payouts, addresses))
    _, _, settings, payouts, addresses = min(panels)
    # Read enclosing faces only after the addresses and roles have been fixed.
    table = DATA / "particle_catalogue/transport-topology.csv.gz"
    face_sha = json.loads(table.with_name("transport-topology.json").read_text())["table_sha256"]
    faces = {}
    for row in records(checked(table, face_sha)):
        key = route(row)
        if row["board"] == "l202" and key in addresses:
            if key in faces:
                raise ValueError("Duplicate enclosing-face record")
            faces[key] = {
                "source_curls": [int(row[f"source_{side}_curl"]) for side in ("left", "right")],
                "receiver_curls": [int(row[f"receiver_curl_{i}"]) for i in range(3)],
                "comparison": row["outcome"],
            }
    rows = []
    for payout, tag, use in zip(payouts, addresses, ("fit", "withheld", "fit"), strict=True):
        component, source, partner, receiver = tag
        rows.append({"bond_work_half_gaps": payout, "role": use, "component_id": component,
                     "source_offset": source, "partner_offset": partner, "receiver_offset": receiver,
                     "enclosing_face_receipt": faces[tag], "calibrated_free_tag_momentum": None,
                     "stopping_work": None, "rest_energy": None})
    low, middle, high = payouts
    return {
        "law": "Reciprocal Seam v3", "level": 202,
        "domain": "Single-seam dipole, one site gap, one third receipt, corrected lower Z and held Z.",
        "selection": "Match all listed native settings and readings. Maximise the endpoint bond span; "
                     "break ties by lowest sorted original addresses. Fit the endpoint payouts only.",
        "eligible_zz_receipts": selected_count,
        "input_sha256": {"catalogue.json": CATALOGUE_SHA, work_name: work_sha, name: spec["sha256"],
                         "particle_catalogue/" + table.name: face_sha},
        "fixed_receipt": {k: (v if k.endswith("axis") else int(v)) for k, v in zip(SETTINGS, settings, strict=True)},
        "site_work_gaps": 1, "bookings": rows,
        "prospective_affine_prediction": {
            "observable": "Independently weighed rest energy of each free, reidentified tag, in one calibration.",
            "hypothesis": "E0(B) = a + b B within this matched preparation class.",
            "withheld_work": middle, "endpoint_work": [low, high],
            "endpoint_coefficients_numerators": [high-middle, middle-low], "common_denominator": high-low,
            "test": "Compare the weighted endpoint estimate with the separately measured held-out rest energy. "
                    "Propagate the shared calibration and all three measurement uncertainties.",
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="Directory for verified release files")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(prepare(args.cache), indent=2, allow_nan=False) + "\n"
    path = HERE / "bond-panel.json"
    if args.verify:
        if result != path.read_text():
            raise ValueError("Frozen bond-work panel differs from released receipts")
        print("Verified the three selected original tags and their prospective fit and holdout roles.")
    else:
        path.write_text(result)
