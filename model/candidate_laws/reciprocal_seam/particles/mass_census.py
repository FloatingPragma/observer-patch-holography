"""Join observed v3 footprints, source-local energy acquisitions and finite conditional predictions."""


import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from io import TextIOWrapper
import json
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[0]
ROW = LAW / "openwave/row_02"
DEFECTS = ROW / "defect_comparison"

OUT = HERE / "mass-census.csv.gz"
RECEIPT = HERE / "mass-census.json"
FIELDS = (
    "board",
    "component_id",
    "shape",
    "signed_shape_class_id",
    "strict_source_offsets",
    "marked_seams",
    "third_receipts",
    "lower_z",
    "upper_z",
    "observed_weak_branch",
    "site_formation_work_gaps",
    "bond_formation_work_half_gaps",
    "endpoint_load_entropy_change_nats",
    "ordered_seam_load_entropy_change_nats",
    "empirical_signed_entropy_nats",
    "matched_targeted_replica_records",
    "conditional_mean_per_intact_unconverted_birth_on_blank",
    "conditional_mean_per_intact_unconverted_birth_on_upper",
    "eligible_compact_source_arms",
    "controlled_compact_energy_arm_issued",
    "controlled_compact_odd_clicks",
    "controlled_compact_pooled_energy_per_accepted_stock",
    "conditional_energy_per_admitted_compact_stock_on_blank",
    "native_excitation_rest_energy",
    "native_excitation_mass_MeV_c2",
)


def read(path):
    return json.loads(path.read_bytes())


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def targeted():
    """Normalize source-specific local readouts and preserve multi-source/footprint multiplicities."""
    by_source = defaultdict(list)
    tables = {}

    def index(board, cid, src, peer, protocol, value):
        key = f"{board}/{src}/{protocol}"
        assert key not in tables
        tables[key] = {"component_id": cid, "source": src, "partner": peer, **value}
        by_source[(board, src)].append(key)

    tagged = read(DEFECTS / "recoil-readiness.json")
    for r in tagged["sources"]:
        src, peer, receiver = r["source_partner_receiver_offsets"]
        index(
            r["board"],
            r["component_id"],
            src,
            peer,
            "weak_charge_panel",
            {
                "receiver": receiver,
                "report": "openwave/row_02/defect_comparison/recoil-readiness.json",
            },
        )

    campaigns = (
        (read(archive_data() / "birth-herald.json")["runs"], False),
        (read(archive_data() / "birth-herald-strata.json")["cases"], True),
    )
    for observations, strata in campaigns:
        for item in observations:
            if strata:
                arm = next(v for v in item["records"] if v["operation"] == "source")
                cid = item["component"]
            else:
                if not item["herald"] or item["operation"] != "source":
                    continue
                arm, cid = item, item["footprint"]
            readout = arm["branch_readings"][0]
            index(
                item["board"],
                cid,
                item["source"],
                item["partner"],
                "compact_on_upper_stratified" if strata else "compact_on_upper_fixture",
                {
                    "background": "weak upper",
                    "energy": readout["energy"],
                    "energy_interval": readout["energy_interval"],
                    "frequency": readout["phase"]["frequency"],
                    "operation": "inward swap and source-local compact yes",
                },
            )

    charged = read(ROW / "compact-lepton-tag.json")
    for i, arm in enumerate(charged["observed_birth_arms"]):
        birth = arm["birth"]
        target = charged["empty_background_energy_by_target"][
            ["only_left", "only_right"][i]
        ]
        index(
            "l13",
            birth["component_id"],
            birth["source_offset"],
            birth["partner_offset"],
            "compact_odd_stock_on_blank",
            {"background": "vacancy", "energy": target["measured_energy"]},
        )
    for arm in read(ROW / "charged-stock-guide.json")["two_booked_guides"]:
        b, o = arm["birth"], arm["observations"]
        k0 = next(row for row in o["momentum_panels"] if row["j"] == 0)
        index(
            "l13",
            b["component_id"],
            b["source_offset"],
            b["partner_offset"],
            "guide_zero_current",
            {
                "ring_ports": o["ring_ports"],
                "energy": k0["measured_energy_from_edge_counts"],
            },
        )
    joint = read(DEFECTS / "electron_decision/criterion.json")
    for s, case in zip(joint["sources"], ("converted_A", "converted_B"), strict=True):
        index(
            "l202",
            s["footprint"],
            s["source"],
            s["partner"],
            "one_stock_in_joint_chamber",
            {
                "background": "weak upper",
                "energy": joint["arms"][case]["survey_exchange_units"],
            },
        )
    for f in read(HERE / "colour-binding.json")["fixtures"]:
        b = f["birth"]
        index(
            f["board"],
            b["component_id"],
            b["source_offset"],
            b["partner_offset"],
            "prepared_colour_face",
            {
                "ports": f["readings"]["colour_singlet_triangle"]["ports"],
                "prepared_singlet_mean": f["readings"]["colour_singlet_triangle"][
                    "measured_seam_sum"
                ],
                "prepared_red_mean": f["readings"]["three_red_triangle"][
                    "measured_seam_sum"
                ],
            },
        )
    thermal = read(HERE / "entropy-thermometer.json")
    b = thermal["source_birth"]
    index(
        "l13",
        b["component_id"],
        b["source_offset"],
        b["partner_offset"],
        "held_colour_entropy_thermometer",
        {
            "direct_singlet_to_symmetric_gap": thermal[
                "independent_colour_binding_gap"
            ],
            "direct_octet_to_symmetric_gap": thermal["direct_octet_pointer"][
                "measured_gap"
            ],
        },
    )
    return by_source, tables


def group(lo, up, linked):
    if lo and up:
        return "both"
    if lo:
        return "lower"
    if up:
        return "upper"
    return "unsigned" if linked else "no_third_receipt"


def generate(destination, archived_atlas):
    catalogue = read(archive_data() / "catalogue-birth-coverage.json")
    targeted_sources, records = targeted()
    stock_table = HERE / "birth-energy-register.csv.gz"
    stock_cert = read(HERE / "birth-energy-register.json")
    assert stock_cert["csv_gz_sha256"] == file_hash(stock_table)
    shape_index = DEFECTS / "signed-shape-index.csv.gz"
    assert (
        file_hash(shape_index) == read(DEFECTS / "signed-shapes.json")["index_sha256"]
    )
    coverage = {}
    supplemental = []
    matched_keys = set()
    checksums = {}
    with (
        destination.open("wb") as fp,
        gzip.GzipFile(filename="", fileobj=fp, mode="wb", mtime=0) as compressed,
    ):
        with TextIOWrapper(compressed, encoding="utf-8", newline="") as buf:
            writer = csv.writer(buf, lineterminator="\n")
            writer.writerow(FIELDS)
            for board, work_name in (
                ("l13", "l13-summary.json"),
                ("l202", "l202-work-entropy.json"),
            ):
                cert = catalogue["boards"][board]
                desc = archive_data() / cert["descriptorDownload"]["file"]
                payload = gzip.decompress(desc.read_bytes())
                assert sha256(payload).hexdigest() == cert["descriptorsSHA256"]
                a = np.frombuffer(
                    payload,
                    dtype=[tuple(pair) for pair in catalogue["descriptorFields"]],
                )
                assert np.all(a["predicate_mask"] == 511) and np.all(
                    a["source"][1:] > a["source"][:-1]
                )
                assert np.all(a["source_gateway"] != a["source_target"]) and np.all(
                    a["partner_gateway"] != a["partner_target"]
                )
                extra = a[a["shape"] == 0]
                control_dtype = np.dtype([("issued", "<i8"), ("clicks", "<i8")])
                meter = np.zeros(len(a), dtype=control_dtype)
                with gzip.open(stock_table, "rt") as input_table:
                    stock_rows = (
                        v for v in csv.DictReader(input_table) if v["board"] == board
                    )
                    for i, (source, v) in enumerate(zip(a, stock_rows, strict=True)):
                        assert (
                            int(source["source"]),
                            int(source["partner"]),
                            int(source["record"]),
                            int(source["rank"]),
                        ) == (
                            int(v["source"]),
                            int(v["partner"]),
                            int(v["record_id"]),
                            int(v["native_rank"]),
                        )
                        donated = int(source["source_word"]) & 3 == 2
                        end = "partner" if donated else "source"
                        other = "source" if donated else "partner"
                        assert int(v["herald_station"]) == int(source[other])
                        assert (
                            int(v["weighed_station"]) == int(source[end])
                            and int(source[end + "_word"]) & 3 == 0
                        )
                        assert (
                            int(v["weighed_frame"]),
                            int(v["weighed_inward_port"]),
                        ) == (int(source[end + "_frame"]), int(source[end + "_target"]))
                        meter[i] = (int(v["energy_arm_issued"]), int(v["odd_clicks"]))
                assert np.all(meter["issued"] > 0)
                keep = a["shape"] != 0
                s = a[keep]
                order = np.lexsort((s["source"], s["record"]))
                s, measured, supplemental_meters = (
                    s[order],
                    meter[keep][order],
                    meter[~keep],
                )
                ids, starts, sizes = np.unique(
                    s["record"], return_index=True, return_counts=True
                )
                lookup = {
                    int(cid): (int(start), int(n), int(s[start]["shape"]))
                    for cid, start, n in zip(ids, starts, sizes, strict=True)
                }
                with gzip.open(shape_index, "rt") as input_table:
                    shape_rows = (
                        v for v in csv.DictReader(input_table) if v["board"] == board
                    )
                    for cid, row in zip(ids, shape_rows, strict=True):
                        assert int(cid) == int(row["component_id"])
                        assert lookup[int(cid)][2] == int(row["signed_shape_class_id"])
                joined_shapes, types = Counter(), Counter()
                acquired, source_sum = 0, 0
                work_path = DEFECTS / f"{board}-work-entropy.csv.gz"
                atlas_path = archived_atlas / f"{board}-browse.csv.gz"
                info = read(DEFECTS / work_name)
                assert file_hash(work_path) == info["sha256_of_per_footprint_csv_gz"]
                assert file_hash(archived_atlas / work_path.name) == file_hash(work_path)
                seen = set()

                def validate_keys(entry, component):
                    src, peer = int(entry["source"]), int(entry["partner"])
                    keys = targeted_sources.get((board, src), ())
                    for key in keys:
                        assert (
                            records[key]["component_id"] == component
                            and records[key]["partner"] == peer
                        )
                        matched_keys.add(key)
                    return keys

                with (
                    gzip.open(work_path, "rt") as work,
                    gzip.open(atlas_path, "rt") as atlas,
                ):
                    for row, browser in zip(
                        csv.DictReader(work), csv.DictReader(atlas), strict=True
                    ):
                        for k in (
                            "component_id",
                            "edges",
                            "third_receipts",
                            "lower_z",
                            "upper_z",
                        ):
                            assert row[k] == browser[k]
                        cid = int(row["component_id"])
                        start, n, signed_shape = lookup[cid]
                        selected = measured[start : start + n]
                        issued = int(selected["issued"].sum())
                        clicks = int(selected["clicks"].sum())
                        controlled_energy = 40 + 30 * clicks / issued
                        assert n == int(row["edges"]) and cid not in seen
                        seen.add(cid)
                        sources = s[start : start + n]
                        keys = [
                            k for entry in sources for k in validate_keys(entry, cid)
                        ]
                        acquired += bool(keys)
                        observed = group(
                            int(row["lower_z"]),
                            int(row["upper_z"]),
                            int(row["third_receipts"]),
                        )
                        types[observed] += 1
                        joined_shapes[str(signed_shape)] += 1
                        source_sum += n
                        writer.writerow(
                            (
                                board,
                                cid,
                                row["shape"],
                                signed_shape,
                                "|".join(map(str, sources["source"])),
                                n,
                                row["third_receipts"],
                                row["lower_z"],
                                row["upper_z"],
                                observed,
                                row["site_work_gaps"],
                                row["bond_work_half_gaps"],
                                row["endpoint_load_entropy_change_nats"],
                                row["ordered_seam_load_entropy_change_nats"],
                                row["empirical_signed_entropy_nats"],
                                "|".join(keys),
                                86,
                                3.5,
                                n,
                                issued,
                                clicks,
                                round(controlled_energy, 6),
                                43,
                                "",
                                "",
                            )
                        )
                assert len(seen) == info["footprints"] == len(ids)
                assert (
                    source_sum
                    == cert["counts"]["complete"]["indexed"]
                    == info["marked_seams"]
                )
                assert len(extra) == cert["counts"]["supplemental"]["indexed"]
                for e, values in zip(extra, supplemental_meters, strict=True):
                    supplemental.append(
                        {
                            "board": board,
                            "source": int(e["source"]),
                            "partner": int(e["partner"]),
                            "station_record": int(e["record"]),
                            "controlled_compact_pooled_energy_per_accepted_stock": round(
                                40 + 30 * int(values["clicks"]) / int(values["issued"]),
                                6,
                            ),
                            "both_in_core": bool(
                                e["source_core"] and e["partner_core"]
                            ),
                            "targeted_record_keys": validate_keys(e, None),
                        }
                    )
                checksums[board] = {
                    "atlas_browse": file_hash(atlas_path),
                    "work_and_entropy": file_hash(work_path),
                    "ldc_birth_descriptors_expanded": cert["descriptorsSHA256"],
                }
                coverage[board] = {
                    "complete_footprints": len(seen),
                    "complete_strict_sources": source_sum,
                    "weak_reading": dict(types),
                    "targeted_replica_footprints": acquired,
                    "new_controlled_per_constituent_energy_footprints": len(ids),
                    "signed_shape_footprints": dict(joined_shapes),
                    "other_indexed_sources_without_complete_footprint": len(extra),
                    "archived_individual_rest_masses": 0,
                }
    assert matched_keys == set(records)
    return {
        "schema": "rs3.footprint-mass-census/v1",
        "csv_sha256": file_hash(destination),
        "fields": FIELDS,
        "domain": "Complete signed footprints in published Level 13 shard-zero interior and Level 202 reporting core. Supplemental original births are listed here by station rather than assigned a complete component.",
        "conditional_mean_per_birth": "On the declared intact release graph a native two-stock singlet has one internal antisymmetric seam and ten boundary incidences. Each boundary contributes 8+1/2 on vacancy or 1/4 on weak upper. Thus means 86 and 3.5 per reproduced birth. These means count a joint pair state in the indicated apparatus. Neither is a measured rest energy for the archived footprint.",
        "compact_protocol": "Uniform blank chamber, remote upper herald, inward full swap and accepted compact lower projection. The supported interior eigenvector has degree five and adjacency eigenvalue -1. Its energy is 8*5+(5+1)/2=43. A footprint supplies one candidate source address per strict seam. Use board and each listed source offset to retrieve independently issued comparisons in birth-energy-register.csv.gz.",
        "rest_energy_columns": "A blank native energy or MeV/c² field means that the archived footprint has no demonstrated independently vacuum-referenced rest-frame energy. The targeted records are fresh controlled preparations, and a footprint can have more than one.",
        "birth_energy_register_sha256": stock_cert["csv_gz_sha256"],
        "signed_shape_index_sha256": file_hash(shape_index),
        "controlled_compact_pooled_energy_per_accepted_stock": "40+30*(pooled odd clicks)/(pooled issued energy comparisons) across separately prepared constituents, grouped by footprint. Each constituent, rather than its enclosing connected footprint, was weighed.",
        "input_sha256": checksums,
        "coverage": coverage,
        "targeted_record_index": records,
        "supplemental_strict_sources": supplemental,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archived-atlas-data", type=Path, required=True, help="Original private Atlas catalogue directory")
    cli.add_argument("--verify", action="store_true")
    opt = cli.parse_args()
    with TemporaryDirectory() as tmp:
        table = Path(tmp) / OUT.name
        result = generate(table, args.archived_atlas_data)
        packed = json.dumps(result, separators=(",", ":"), allow_nan=False)
        if opt.verify:
            if json.loads(packed) != read(RECEIPT) or file_hash(table) != file_hash(
                OUT
            ):
                raise ValueError("Catalogue mass register changed")
            print(
                "Verified both boards, all footprint/birth links, supplemental sources, and matched replica tags."
            )
        else:
            OUT.write_bytes(table.read_bytes())
            RECEIPT.write_text(packed + "\n")
