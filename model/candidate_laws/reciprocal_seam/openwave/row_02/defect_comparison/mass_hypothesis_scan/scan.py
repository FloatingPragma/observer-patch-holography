"""Enumerate mass hypotheses for every archived receiving footprint with a corrected Z sign.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import tempfile
from collections import Counter
from decimal import Decimal, localcontext
from itertools import product
from pathlib import Path

from ...neutral_pair_threshold import DOUBLE, VACANT, WEAK_NUMBER, charged_write
from ..candidate_identifiability.audit import checked, records, route
from ..catalogue import CATALOGUE_SHA, FAMILIES, fetch_checked, sha256
from ..spectrum_test.work_spectrum import LEPTONS, REFERENCE

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
BOARDS = {"l13": "l13-summary.json", "l202": "l202-work-entropy.json"}
BRANCHES = ("lower", "upper")
STATUS = "untested_missing_same_tag_mass_readout"
NEUTRAL_THRESHOLD_HASH = "74894b2960f41769dc2a0f9a24cbb8252573ada72339c883a2667a582c42b221"
FIELDS = (
    "board", "component_id", "observed_branch", "lower_z", "upper_z", "third_receipts",
    "source_offset", "partner_offset", "receiver_offset", "receiver_incoming_byte",
    "native_trial", "native_chart", "held_axis",
    "shape", "site_work_gaps", "bond_work_half_gaps", "ordered_seam_load_entropy_change_nats",
    "matched_branch_property_panel", "bond_recoil_panel_role", "mass_hypothesis",
    "trial_mass_eV_over_c2", "test_status", "measured_rest_mass_eV_over_c2",
    "strict_formations", "summed_pre_weak_count", "summed_post_weak_count",
    "site_work_offset_coefficient", "bond_work_offset_coefficient",
    "offset_control_site_work_gaps", "offset_control_bond_work_half_gaps",
)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def trial_dictionary():
    masses = {
        "lower": [(f"{name}_reference", Decimal(mass) * 1_000_000)
                  for name, (mass, error) in LEPTONS.items()],
        "upper": [("neutral_zero", Decimal("0")), ("neutral_0p01", Decimal("0.01")),
                  ("neutral_0p05", Decimal("0.05"))],
    }
    trial_pc = {"lower": (Decimal("1000000"), Decimal("2000000")),
                "upper": (Decimal("0.01"), Decimal("0.02"))}
    branches = {}
    with localcontext() as ctx:
        ctx.prec = 60
        for branch in BRANCHES:
            hypotheses = []
            for label, rest in masses[branch]:
                expected = []
                for pc in trial_pc[branch]:
                    energy = (rest**2 + pc**2).sqrt()
                    # Rationalising E - E0 preserves precision for a heavy trial mass.
                    increment = pc**2 / (energy + rest)
                    expected.append({"pc_eV": str(pc), "total_E_eV": format(energy, ".16g"),
                                     "E_minus_E0_eV": format(increment, ".16g")})
                hypotheses.append({"id": label, "trial_mass_eV_over_c2": str(rest),
                                   "prospective_free_shell": expected})
            branches[branch] = hypotheses
    return branches


def native_mass_readouts():
    fields = {
        "recoil-readiness.json": "native_proper_momentum_recoil_or_stopping_work_reading",
        "phase-weighing.json": "native_rest_energy_reading",
        "two-drive-recoil.json": "Reciprocal_Seam_v3_native_rest_energies",
    }
    readings = {name: read_json(DATA / name)[field] for name, field in fields.items()}
    if any(value is not None for value in readings.values()):
        raise ValueError("New native mass reading. Join its tag, calibration and uncertainty before scoring.")
    return readings


def verify_conservation():
    path = checked(DATA.parent / "neutral-pair-threshold.json", NEUTRAL_THRESHOLD_HASH)
    prior = read_json(path)
    strict_before, strict_after = set(), set()
    columns = branches = 0
    for left, right in product(range(len(WEAK_NUMBER)), repeat=2):
        columns += 1
        before = WEAK_NUMBER[left] + WEAK_NUMBER[right]
        for (_, _, a, b), amplitude in charged_write(left, right).items():
            if not amplitude:
                continue
            branches += 1
            after = WEAK_NUMBER[a] + WEAK_NUMBER[b]
            if after != before:
                raise ValueError("Native write failed to conserve weak constituent count")
            if {left, right} == {DOUBLE, VACANT}:
                strict_before.add(before)
                strict_after.add(after)
                if (WEAK_NUMBER[a], WEAK_NUMBER[b]) != (1, 1):
                    raise ValueError("Strict branch no longer yields two weak singles")
    if (columns != prior["native_repair_columns_with_weak_and_colour_count_conservation"]
            or prior["weak_constituents_five_vacancy_blank_vs_loaded_reference_and_output"] != [0, 2, 2]
            or strict_before != {2} or strict_after != {2}):
        raise ValueError("Weak-count certificate differs from neutral-threshold experiments")
    return {"source": "../../neutral-pair-threshold.json", "sha256": NEUTRAL_THRESHOLD_HASH,
            "native_input_columns": columns, "nonzero_output_branches": branches,
            "strict_before": strict_before.pop(), "strict_after": strict_after.pop()}


def native_receipts(path, expected):
    total = Counter()
    counts = Counter()
    witnesses = {}
    bookings = set()
    for row in records(path):
        address = route(row)
        component = address[0]
        if address in bookings:
            raise ValueError(f"Duplicate original delivery {address}")
        bookings.add(address)
        total[component] += 1
        if row["active_axis"] == "Z":
            branch = {"0": "lower", "1": "upper"}[row["corrected_active"]]
            key = component, branch
            counts[key] += 1
            detail = (*address[1:], int(row["incoming_byte"]), int(row["trial"]),
                      int(row["chart"]), row["partner_axis"])
            if key not in witnesses or detail < witnesses[key]:
                witnesses[key] = detail
    if len(bookings) != expected:
        raise ValueError("Native delivery ledger incomplete")
    return total, counts, witnesses


def enumerate_board(board, release, cache, trials, metered, panel, conservation, writer, digests):
    work_info = read_json(DATA / BOARDS[board])
    work_name = f"{board}-work-entropy.csv.gz"
    work_sha = work_info["sha256_of_per_footprint_csv_gz"]
    work = checked(DATA / work_name, work_sha)
    ledger_name = f"{board}-receipts.csv.gz"
    ledger_info = release["files"][ledger_name]
    ledger = fetch_checked(cache / ledger_name, ledger_info["url"], ledger_info["sha256"])
    digests.update({work_name: work_sha, ledger_name: ledger_info["sha256"]})
    total, counts, witnesses = native_receipts(ledger, ledger_info["rows"])
    caseload = Counter()
    attempts = Counter()
    scanned = set()
    for row in records(work):
        component = int(row["component_id"])
        if component in scanned:
            raise ValueError(f"Repeated footprint {board} {component}")
        scanned.add(component)
        if int(row["third_receipts"]) != total[component]:
            raise ValueError(f"Delivery count differs for {board} {component}")
        signs = [sign for sign in BRANCHES if counts[component, sign]]
        if any(int(row[f"{sign}_z"]) != counts[component, sign] for sign in BRANCHES):
            raise ValueError(f"Corrected Z count differs for {board} {component}")
        caseload["+".join(signs) or "neither"] += 1
        repairs = int(row["edges"])
        pre_count = repairs * conservation["strict_before"]
        post_count = repairs * conservation["strict_after"]
        payout_coefficient = pre_count - post_count
        for branch in signs:
            detail = witnesses[component, branch]
            for hypothesis in trials[branch]:
                # For both storage assays: E_trial(stocks) = E_meter(stocks) + alpha N_weak.
                # The result for these archive inputs holds for every common conversion
                # from eV to the individual meter's gap unit, as the added work is zero.
                offset_change_eV = Decimal(hypothesis["trial_mass_eV_over_c2"]) * payout_coefficient
                if offset_change_eV or payout_coefficient:
                    raise ValueError("The conserved-offset control changed a reconstructed payout")
                writer.writerow([
                    board, component, branch, row["lower_z"], row["upper_z"], row["third_receipts"],
                    *detail, row["shape"], row["site_work_gaps"], row["bond_work_half_gaps"],
                    row["ordered_seam_load_entropy_change_nats"], int((board, component, branch) in metered),
                    panel.get((board, component, branch), ""), hypothesis["id"],
                    hypothesis["trial_mass_eV_over_c2"], STATUS, "", repairs, pre_count, post_count,
                    payout_coefficient, payout_coefficient, row["site_work_gaps"], row["bond_work_half_gaps"],
                ])
                attempts[branch] += 1
    if len(scanned) != work_info["footprints"] or not total.keys() <= scanned:
        raise ValueError(f"Catalogue domain differs from original ledger for {board}")
    return {
        "complete_footprints": len(scanned), "original_deliveries_checked": sum(total.values()),
        "corrected_Z_observations": sum(counts.values()),
        "footprint_classes": dict(caseload), "footprints_enumerated": len(scanned) - caseload["neither"],
        "branch_specific_mass_trials": dict(attempts),
        "conserved_offset_trials_reproducing_both_meter_readings": sum(attempts.values()),
        "independently_weighed_native_tags": 0,
    }


def run(cache):
    manifest = fetch_checked(cache / "catalogue.json", FAMILIES + "catalogue.json", CATALOGUE_SHA)
    release = read_json(manifest)
    readouts = native_mass_readouts()
    conservation = verify_conservation()
    metered_path = DATA / "candidate_identifiability/results.json"
    metered = {(r["board"], r["component_id"], r["archived_branch"])
               for r in read_json(metered_path)["same_route_replica_property_panels"]}
    panel_path = DATA / "spectrum_test/bond-panel.json"
    panel = {}
    for booking in read_json(panel_path)["bookings"]:
        if any(booking[k] is not None for k in ("calibrated_free_tag_momentum", "stopping_work", "rest_energy")):
            raise ValueError("A native bond-panel weighing is available. Evaluate its mass hypotheses.")
        panel["l202", booking["component_id"], "lower"] = booking["role"]
    digests = {"catalogue.json": CATALOGUE_SHA, "../neutral-pair-threshold.json": conservation["sha256"]}
    for path in [metered_path, panel_path, *(DATA / name for name in readouts)]:
        digests[str(path.relative_to(DATA))] = sha256(path)
    branches = trial_dictionary()
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(FIELDS)
    boards = {board: enumerate_board(board, release, cache, branches, metered, panel, conservation,
                                     writer, digests)
              for board in BOARDS}
    compressed = io.BytesIO()
    with gzip.GzipFile(fileobj=compressed, mode="wb", mtime=0, filename="") as out:
        out.write(buffer.getvalue().encode("utf-8"))
    table = compressed.getvalue()
    ntrials = sum(sum(b["branch_specific_mass_trials"].values()) for b in boards.values())
    result = {
        "law": "Reciprocal Seam v3, release 20261201-versioned-v3",
        "scope": "Every complete footprint with at least one corrected Z third-observer delivery in the two published cuts. A mixed footprint is enumerated independently for each observed branch.",
        "boards": boards, "reference": REFERENCE, "hypotheses_by_observed_branch": branches,
        "neutral_trial_choice": "Illustrative null, one reference scale and five times that scale at 0.01 eV. No flavour association or absolute neutrino-mass input.",
        "signature_units": "For each trial mass the proposed free relativistic shell specifies E and E-E0 in eV at two independently prescribed nonzero momenta, expressed as pc in eV. These momenta were not applied to the original native tags. Under the zero-mass trial E=pc; an initially at-rest massive-target recoil protocol is inapplicable to this limit.",
        "original_native_mass_readouts": readouts, "statuses": {STATUS: ntrials},
        "conserved_offset_control": {
            "finite_certificate": conservation,
            "model": "Add a trial energy offset alpha per weak constituent to each storage assignment, using an arbitrary common conversion of the trial rest energy to apparatus units. Vacancy and colour carry zero, either weak single carries one, and the determinant double carries two.",
            "readout": "Repair-work payout is the pre-minus-post storage change. For each trial row the additive offset gain is N_before - N_after, exactly zero both for the site and bond assignments. Unchanged exterior stocks cancel. The final CSV columns give the offset-augmented predictions in the original units and can be compared directly to the archived payouts.",
            "footprint_scope": "The two constituent totals are sums over e forming repairs on separate matched replicas. Both equal 2e. They do not assert a joint simultaneous work balance on the entire footprint.",
            "interpretation": "All enumerated offsets reproduce both work readings. Every nonnegative offset, including values between the grid points, has the same exact coefficient. This tests sensitivity of the archived formation-work readouts to this specified additive term. It supplies no free-tag rest mass.",
        },
        "mass_test": "No per-tag vacuum-referenced free spatial mass-shell or calibrated momentum/stopping-work record is available. The reversible formation payouts, terminal Z records and separate apparatus energies carry no inferred mass value in this enumeration. No hypothesis is scored as passing.",
        "trial_fields": "One row per board, footprint, observed weak branch and mass hypothesis. Addresses, inbox byte, trial and chart give the lexicographically first original receipt witnessing that branch. The matched property-panel flag refers to the same footprint and observed branch. Blank measured mass denotes an absent reading. Source and receiver addresses are native offsets.",
        "evidence": {"catalogue_work": "../DATA_DICTIONARY.md",
                     "matched_receivers": "../candidate_identifiability/README.md",
                     "recoil_and_exchange_energy": "../recoil_identifiability/README.md",
                     "withheld_bond_prediction": "../spectrum_test/bond-panel.json"},
        "inputs_sha256": digests,
        "mass_trials_csv_gz_sha256": hashlib.sha256(table).hexdigest(),
    }
    return table, (json.dumps(result, indent=2) + "\n").encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(tempfile.gettempdir()) / "oph-candidate-audit")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    table, summary = run(args.cache)
    for name, content in (("mass-trials.csv.gz", table), ("scan-results.json", summary)):
        path = HERE / name
        if args.verify:
            if path.read_bytes() != content:
                raise ValueError(f"Changed mass-scan receipt {path}")
        else:
            path.write_bytes(content)
    if args.verify:
        print("Verified catalogue domains, native receipt joins, all mass trials and their missing mass readouts.")


if __name__ == "__main__":
    main()
