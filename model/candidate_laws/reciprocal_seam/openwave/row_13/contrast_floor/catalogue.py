"""Bounded join of the named Level 202 charge paths to the separation test."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from ...row_12.rim_singlet import verify
from .measure import HERE, gap, require, template

RUN = "level202-r7904"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def join(archive, ldc):
    register = json.loads(
        (
            HERE.parents[2] / "particles/defect_weighing/catalogue/receipt.json"
        ).read_bytes()
    )
    base = ldc / "docs/LSS/data/excitations"
    out = {"release": register["release"], "stocks": {}, "inputs": {}}
    for tag, row in register["runs"].items():
        name = base / (tag + ".json")
        chart = json.loads(name.read_bytes())
        require(
            digest(archive / tag / "manifest.json")
            == chart["native_manifest_sha256"]
            == row["manifest_sha256"]
            and digest(name) == row["index_sha256"]
            and chart["catalogue_sha256"] == row["catalogue_sha256"]
            and chart["release"] == register["release"],
            "Nested cut",
        )
        counts = {
            x["initial_charge_thirds"]: x["owners"]
            for x in chart["native_stocks"]
            if x["payload"] == "prepared_five_code_single"
        }
        out["stocks"][tag] = dict(
            manifest=row["manifest_sha256"],
            index=row["index_sha256"],
            upper=counts[0],
            lower=counts[-3],
            colour=counts[1],
            residual=counts[1] - 3 * counts[-3],
            balancing_ratio=str(F(counts[-3], counts[1])),
        )

    def read(slug):
        path = base / f"{RUN}-{slug}.json"
        x = json.loads(path.read_bytes())
        require(
            x["run"] == RUN
            and x["release"] == register["release"]
            and x["native_manifest_sha256"] == register["runs"][RUN]["manifest_sha256"]
            and x["catalogue_sha256"] == register["runs"][RUN]["catalogue_sha256"],
            "Acquisition",
        )
        out["inputs"][slug] = digest(path)
        return x

    census = read("quark-rims-census")
    out["rim_counts"] = census["counts"]
    out["distinct_dipoles"] = census[
        "distinct_dipoles_with_matches_at_both_ends_on_one_face"
    ]
    identity = read("identity-audit")
    weak = identity["sharp_endpoint_pairs"]
    require(
        all(
            {t["first_charge_thirds"], t["second_charge_thirds"]} == {-3, 0}
            for t in weak
        )
        and sum(t["seams"] for t in weak) == identity["totals"]["strict_seams"]
        and identity["totals"]["footprints"] == out["rim_counts"]["footprints"],
        "Two weak charges per formation",
    )
    out["strict"] = weak
    triple = read("triple-phase")
    dyads = triple["archive"]["oriented_seams"]
    require(
        len(dyads) == 3 and len(set(sum(dyads, []))) == 6, "Three separate contacts"
    )
    out["three_contacts_component"] = triple["component_id"]
    face = read("quark-rims")["representative"]
    rec = read("rim-transfer")["commissioned"]["named_selective_control"]
    verify.verify(archive / RUN)
    old = json.loads((verify.HERE / "readings.json").read_bytes())
    require(
        old["inputs_sha256"]["witness"] == out["inputs"]["quark-rims"]
        and face["component_id"] == rec["component_id"] == old["component"]
        and face["face_id"] == rec["face_id"] == old["face"],
        "Same face",
    )
    for sign in ("lower", "upper"):
        for key in ("rows", "charges_thirds"):
            require(face["paths"][sign][key] == old[sign][key], "One path")
    require(
        rec["booked_source_row"] == face["paths"]["lower"]["rows"][2]
        and rec["booked_receiver_row"] == 251,
        "Exit",
    )
    for arm, rows in rec["arms"].items():
        pulse = int(arm == "exchange")
        require(
            [r["sweeps"] for r in rows] == [0, 1, 2]
            and all(
                r["receiver_charge_thirds"] == pulse
                and r["source_to_receiver_field_thirds"] == -pulse
                and r["lower_weak_near_far_thirds"] == [-3, 1, 1 - pulse]
                and r["upper_weak_near_far_thirds"] == [0, 1, 1]
                for r in rows
            ),
            "Counterpart controls",
        )
    out["witness"] = dict(
        component=old["component"],
        face=old["face"],
        paths=face["paths"],
        exit=[rec["booked_source_row"], rec["booked_receiver_row"]],
    )
    # Count supported neighbours with original placements fixed. Minority
    # and colour names are not measured for the coarser comparison.
    A = gap()
    bounds = []
    for s in (0, 1):
        q = template()
        if s == 0:
            q = (q == 1) * 1 + (q == 0) * (-3)

        def supported(mask):
            sub = A[mask][:, mask]
            return dict(
                words=len(sub), maximum_neighbours=int(sub.sum(axis=1).max(initial=0))
            )

        four = [
            supported((q[:, list(k)] == 1).all(axis=1))
            for k in combinations(range(9), 4)
        ]
        named = (q[:, [1, 2, 4, 5]] == 1).all(axis=1)
        pair = named & (q[:, 0] != q[:, 3])
        sharp = pair & (q[:, 0] == -3)
        data = dict(
            arbitrary_regrouping=max(t["maximum_neighbours"] for t in four),
            actual_triples=supported(pair),
            read_both_signs=supported(sharp),
            free_positive_control=supported(q[:, 0] <= 1),
        )
        require(
            data["arbitrary_regrouping"] == 4
            and data["actual_triples"]["maximum_neighbours"] == 3
            and data["read_both_signs"]["maximum_neighbours"] == 2
            and data["free_positive_control"]["maximum_neighbours"] == 8,
            "Score ceilings",
        )
        bounds.append(data)
    out["bounds_by_charge"] = bounds
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--ldc", type=Path, default=HERE.parents[6] / "large-defect-collider"
    )
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = json.dumps(join(args.archive, args.ldc), indent=2) + "\n"
    dest = HERE / "catalogue.json"
    if args.write:
        dest.write_text(data)
    else:
        require(data == dest.read_text(), "Changed catalogue record")
    print(data)
