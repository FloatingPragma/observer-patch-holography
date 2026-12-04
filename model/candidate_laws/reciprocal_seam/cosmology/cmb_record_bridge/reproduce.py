"""Rebuild the finite CMB bandpower examples and the Level 4 record receipt."""

import argparse
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def dot(a, b):
    return sum(int(x) * int(y) for x, y in zip(a, b, strict=True))


def covariance_examples():
    # Two readout rows on three independent, zero-mean source modes. Entries
    # of p and q are variances, not the amplitudes of a single realization.
    p, q = (2, 1, 2), (1, 3, 1)
    rows = ((1, 1, 1), (0, 1, 2))
    difference = tuple(x - y for x, y in zip(p, q, strict=True))
    seen = tuple(dot(row, p) for row in rows)
    require(seen == tuple(dot(row, q) for row in rows), "Visible difference in example")
    temperature = (1, 1, 1)
    examples = []
    for polarization in ((0, 1, 2), (1, -1, 1)):
        tt, te, ee = [tuple(x * y for x, y in zip(a, b, strict=True)) for a, b in (
            (temperature, temperature), (temperature, polarization), (polarization, polarization)
        )]
        cps = [{tag: dot(row, powers) for tag, row in zip(("TT", "TE", "EE"), (tt, te, ee))}
               for powers in (p, q)]
        require(all(x["TT"] > 0 and x["TT"] * x["EE"] - x["TE"] ** 2 > 0 for x in cps),
                "Detector output covariance is not positive definite")
        examples.append({"temperature_response": temperature, "polarization_response": polarization,
                         "target_rows": {"TT": tt, "TE": te, "EE": ee},
                         "target_response_to_hidden_direction": [dot(row, difference) for row in (tt, te, ee)],
                         "target_p": cps[0], "target_q": cps[1]})
    require(examples[0]["target_p"] == {"TT": 5, "TE": 5, "EE": 9} and
            examples[0]["target_q"] == {"TT": 5, "TE": 5, "EE": 7} and
            examples[1]["target_p"] == {"TT": 5, "TE": 3, "EE": 5} and
            examples[1]["target_q"] == {"TT": 5, "TE": -1, "EE": 5}, "Control contrast changed")
    return {"domain": "synthetic calibrated finite detector example, not OPH or sky measurements",
            "source_p": p, "source_q": q, "rows": rows, "same_records": seen,
            "hidden_direction": difference, "cases": examples}


def archive_receipt(archive):
    manifest_bytes = (archive / "level4/manifest.json").read_bytes()
    require(sha256(manifest_bytes).hexdigest() == MANIFEST, "Wrong Level 4 manifest")
    m = json.loads(manifest_bytes)
    require(m["release"] == RELEASE and m["run"] == "level4" and m["closure_certified"] and
            m["owners"] == m["reporting_owners"] == 5120, "Not the declared complete sphere")
    for field, file in (("native_kernel_sha256", "coupled_run.cpp"),
                        ("electric_kernel_sha256", "electric_run.cpp")):
        require(sha256((LAW / "coupled" / file).read_bytes()).hexdigest() == m[field], f"Mismatch {field}")
    pins = {}

    def read(name):
        raw = (archive / name).read_bytes()
        pin = m["files"][name]
        require(len(raw) == pin["bytes"] and sha256(raw).hexdigest() == pin["sha256"], f"Mismatch {name}")
        pins[name] = pin["sha256"]
        return raw

    n = m["owners"]
    base = "level4/material/"
    rows = np.frombuffer(read(base + "rows.u8"), dtype="u1").reshape(n, 48)
    e = np.frombuffer(read(base + "electric.i8"), dtype="i1").reshape(n, 8).astype(np.int64)
    neighbors = np.frombuffer(read(base + "neighbors.u32"), dtype="<u4").reshape(n, 3)
    back = np.frombuffer(read(base + "reverse.u8"), dtype="u1").reshape(n, 3)
    receipt = json.loads(read(base + "electric-summary.json"))
    require(receipt["seed"] == m["seed"] and receipt["shot"] == 0 and
            receipt["unit"] == "e/3" and receipt["missing_i8"] == -128 and
            receipt["producer_sha256"] == m["electric_kernel_sha256"] and
            receipt["electric_sha256"] == pins[base + "electric.i8"] and
            all(pins[base + key] == value for key, value in receipt["input_sha256"].items()),
            "Electric cohort does not match the pinned preparation")
    owners = np.arange(n, dtype=np.int64)[:, None]
    slots = np.arange(3, dtype=np.int64)[None, :]
    require(np.all(neighbors < n) and np.all(back < 3) and np.all(neighbors != owners) and
            np.all(neighbors[neighbors, back] == owners) and np.all(back[neighbors, back] == slots),
            "Bad reciprocal geometry")
    service = rows[:, 4:7] >> 4
    flux = e[:, :3].copy()
    require(np.all(np.isin(service, [0, 1, 3])) and np.all((flux == -128) == (service == 3)) and
            np.all(service == service[neighbors, back]) and np.all(flux[service == 0] == 0),
            "Missing, quiet, or reciprocal service fields disagree")
    completed = service < 2
    # An unreported seam is not a zero observation. It is excluded from this
    # primary-ledger comparison, whose measured changes balance exactly.
    flux[~completed] = 0
    require(np.all((flux + flux[neighbors, back])[completed] == 0), "Peer charge signs disagree")
    initial, settled = e[:, 5], e[:, 6]
    require(np.all(flux.sum(axis=1) == settled - initial), "Owner charge and flux disagree")
    iedge, sedge = np.where((owners < neighbors) & completed)
    j_edge = neighbors[iedge, sedge]
    f_edge = flux[iedge, sedge]
    require(len(iedge) == receipt["counts"]["strict_seams"] + receipt["counts"]["quiet_seams"],
            "Completed edge count differs from the receipt")
    charged_move = f_edge != 0
    left_level = rows[iedge[charged_move], 0].astype(np.int64) - 1
    right_level = rows[j_edge[charged_move], 0].astype(np.int64) - 1
    require(int(charged_move.sum()) == receipt["counts"]["nonzero_strict_seams"] and
            np.all(np.abs(left_level) == 1) and np.all(left_level == -right_level) and
            np.all(f_edge[charged_move] == 3 * left_level), "Nonzero repair did not move a sharp −e")

    with ZipFile(BytesIO(read(m["journal"]))) as z, z.open("first_receipts.npy") as source:
        require(np.lib.format.read_magic(source) == (1, 0), "Unexpected journal format")
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(source)
        require(shape == (n, n) and not fortran and dtype == np.dtype("<u2"), "Wrong receiver array")
        words = np.frombuffer(source.read(2 * n), dtype=dtype)
    valid = words != 65535
    versions = words >> 4
    delivered_load = (words >> 2) & 3
    require(words[0] == 3 and int(valid.sum()) > 1 and
            np.array_equal(delivered_load[valid], rows[valid, 0]), "Receiver 0 join failed")

    def compare(use):
        load = np.where(use, delivered_load.astype(np.int64) - 1, 0)
        # Constant weights restricted to named arrivals check net change.
        # The independent load-weighted read tests a mixed charge projection.
        def compare_weight(w):
            before, after = dot(w, initial), dot(w, settled)
            from_seams = dot(w[iedge] - w[j_edge], f_edge)
            require(after - before == from_seams, "Independent weighted seam readback did not close")
            return {"cut_0_stock": before, "cut_1_stock": after, "cut_1_minus_0_stock": after - before,
                    "signed_seam_reconstruction": from_seams}

        net = compare_weight(use.astype(np.int64))
        weighted = compare_weight(load)
        size = int(use.sum())
        coverage = use[iedge[charged_move]].astype(np.int64) + use[j_edge[charged_move]]
        counts = np.bincount(coverage, minlength=3).tolist()
        require(3 * counts[1] + 6 * counts[2] == weighted["cut_1_minus_0_stock"],
                "Counting fully or partly reported transfers failed to recover the mixed projection")
        cov = Fraction(size * weighted["cut_1_minus_0_stock"] - int(load.sum()) * net["cut_1_minus_0_stock"],
                       size * size)
        return {"named_origins": size, "first_load_minus_one_sum": int(load.sum()),
                "nonzero_strict_transfers_with_0_1_2_endpoints_in_cohort": counts,
                "net_sharp_charge_in_thirds": net, "first_load_weighted_sharp_charge_in_thirds": weighted,
                "population_covariance_first_load_and_charge_change_in_thirds": str(cov)}

    last = int(versions[valid].max())
    early = compare(valid & (versions <= last // 2))
    sealed = compare(valid)
    require(early["net_sharp_charge_in_thirds"]["cut_1_minus_0_stock"] != 0 and
            sealed["net_sharp_charge_in_thirds"]["cut_1_minus_0_stock"] == 0 and
            sealed["first_load_weighted_sharp_charge_in_thirds"]["cut_1_minus_0_stock"] != 0,
            "The boundary and cancellation controls stopped discriminating")
    return {"release": RELEASE, "manifest_sha256": MANIFEST, "seed": m["seed"], "electric_shot": 0,
            "native_kernel_sha256": m["native_kernel_sha256"], "electric_kernel_sha256": m["electric_kernel_sha256"],
            "verified_files_sha256": pins, "owner": 0, "completed_undirected_seams_audited": len(iedge),
            "early_last_journal_version": last // 2, "early": early, "last_journal_version": last, "sealed": sealed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = {"level4_measured_record_projection": archive_receipt(args.archive),
           "exact_countermodels": covariance_examples()}
    receipt = json.dumps(out, indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(receipt == (HERE / "receipt.json").read_text(), "Result differs from checked receipt")
    else:
        print(receipt, end="")


if __name__ == "__main__":
    main()
