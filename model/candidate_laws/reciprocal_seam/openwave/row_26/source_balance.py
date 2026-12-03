"""Join a local reversible work balance to the archived 80-station 1→3 source switch."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT
from ...thermal_probes.work.work_probe import before, instrument, observed, trial, unload
from ..row_02.common_port import strict_components
from ..row_02.herald import require
from ..row_02.regional_insertion import MATCHED, RECORDS, RESULT, SOURCE_SEED, isolated_births
from ..row_02.tagged_energy import transducer
from .exterior_source_probe import transfers


HERE = Path(__file__).resolve().parent


def energy_parts(nodes, incident, loads):
    internal = crossing = 0
    for a, b in incident:
        marked = int({loads[a], loads[b]} == {0, 2})
        if a in nodes and b in nodes:
            internal += marked
        else:
            crossing += marked
    return {"site": sum((loads[a]-1)**2 for a in nodes),
            "internal_bond": internal, "crossing_bonds": crossing}


def measure_arm(graph, rows, donor, receiver):
    nodes = (receiver, donor)  # Registered repair meter expects vacancy first.
    history = observed(lambda n: (tuple(map(int, graph[n])), rows[n]))
    rank = next(d for d, other, *_ in history(donor)[2] if other == receiver)
    incident = sorted({tuple(sorted((n, peer))) for n in nodes for _, peer, *_ in history(n)[2]})
    support = sorted({n for edge in incident for n in edge})
    cuts = {"preparation": 0, "before_source_service": rank, "release": None}
    loads = {cut: {n: before(history, n, depth) for n in support} for cut, depth in cuts.items()}
    energies = {cut: energy_parts(nodes, incident, values) for cut, values in loads.items()}
    local = instrument(history, nodes, rank)
    initial = tuple(loads["before_source_service"][n] for n in nodes)
    final = tuple(loads["release"][n] for n in nodes)
    require(all(e[0] <= rank for n in nodes for e in history(n)[2]),
            "Later source service would need its own boundary balance")
    exchange, written, blank = transducer()
    if initial == (0, 2):
        # The registered work chart starts with the vacancy. In the other
        # end's chart the signed collar label is reversed. Resolve the actual
        # write on both signed collars before coupling the common weight.
        for order, signed in (((VACANT, DOUBLE), -2), ((DOUBLE, VACANT), 2)):
            col = strict_components(*order)
            require(sp.Matrix.vstack(sp.zeros(1, 1), col[0,signed], col[1,signed]) == written,
                    "The native collar column differs in the other orientation")
    balances = {}
    for model in ("site", "bond"):
        result = trial(initial, ["repair"], local, model, initial=0)
        require(tuple(result["final_loads"]) == final, "Wrong release on the added weight arm")
        gain = result["weight_half_units"][-1]
        if initial == (0, 2):
            # The weight couples only to the known sharp branch of the native
            # write. Check the lift on its exact coherent column and inverse.
            h = sp.diag(local(initial, model), *([local(final, model)+gain]*8))
            require(exchange*blank == written and exchange*written == blank
                    and exchange.H*h*exchange == h, "Coherent transfer fails energy balance")
        def energy(cut):
            parts = energies[cut]
            return parts["site"] if model == "site" else parts["internal_bond"]+parts["crossing_bonds"]
        require(energy("before_source_service") == energy("release")+gain,
                "End-of-service balance failed")
        stored = result["weight_after_secondary_half_units"] + 2*result["secondary_load_excited"]
        require(stored == gain, "Secondary read counts a quantum twice")
        balances[model] = {
            "source_material": {cut: energy(cut) for cut in cuts},
            "work_weight_before_then_after_service": result["weight_half_units"],
            "work_weight_after_unloading": result["weight_after_secondary_half_units"],
            "inside_secondary_excited": result["secondary_load_excited"],
            "release_material_plus_retained_storage": energy("release")+stored,
        }
    return {"service_rank": rank, "enrolled_incident_bonds": incident,
            "registered_loads": loads, "energy_parts_in_half_gaps": energies, "meters": balances}


def import_control(arms):
    # Two alternate targets for the same calibrated unloading stroke. Both
    # begin empty. Only the inside target belongs to the assayed region.
    receipts = {}
    for source, arm in arms.items():
        for target in ("outside", "inside"):
            final_weight, bit = unload(2, 0, reserve=0)
            require((final_weight, bit) == (0, 1) and unload(final_weight, bit, 0) == (2, 0),
                    "Transfer calibration failed")
            inside = bit if target == "inside" else 0
            outside = bit-inside
            require(2 == final_weight + 2*(inside+outside), "External assay failed to close")
            readback_weight, cleared = unload(0, inside, reserve=0)
            require((readback_weight, cleared) == (2*inside, 0), "Independent readback failed")
            receipts[f"{source}_to_{target}"] = {
                "outside_feeder_before_then_after": [2, final_weight],
                "outside_dummy_excited": outside, "inside_ballast_excited": inside,
                "net_half_gaps_imported": 2*inside,
                "fresh_readback_weight_on_replica": readback_weight,
                "inside_total_with_ballast": {
                    model: meter["release_material_plus_retained_storage"] + 2*inside
                    for model, meter in arm["meters"].items()},
            }
    return receipts


def run():
    selection, total = isolated_births()
    donor, receiver = selection[0]
    require((donor, receiver) == (1, 3), "Different entropy source")
    entropy = json.loads(RESULT.read_bytes())
    hashes = {f.name: sha256(f.read_bytes()).hexdigest() for f in (MATCHED, RECORDS, RESULT)}
    require(all(hashes[f.name] == entropy["inputs_sha256"][f.name] for f in (MATCHED, RECORDS))
            and entropy["level1"]["owners"] == [donor, receiver], "Entropy inputs differ")
    with np.load(MATCHED, allow_pickle=False) as archive:
        require(int(archive["seed"]) == SOURCE_SEED and int(archive["level"]) == 1, "Wrong sphere")
        graph, reverse = archive["neighbors"], archive["reverse"]
        off, on = archive["rows"][0, donor]
        require(transfers(graph, reverse, on) == transfers(graph, reverse, off) | {(donor, receiver)}
                and np.array_equal(np.flatnonzero(off[:,0] != on[:,0]), [donor])
                and np.array_equal(np.flatnonzero(off[:,1] != on[:,1]), [donor,receiver]),
                "Additional material changes on the archived sphere")
        arms = {k: measure_arm(graph, rows, donor, receiver) for k, rows in (("blank",off),("formed",on))}
    require(arms["blank"]["enrolled_incident_bonds"] == arms["formed"]["enrolled_incident_bonds"]
            and (1,25) in arms["formed"]["enrolled_incident_bonds"], "Missing boundary gateway")
    difference = {}
    for model in ("site", "bond"):
        off_meter, on_meter = (arms[k]["meters"][model] for k in ("blank", "formed"))
        delta = {cut: v-off_meter["source_material"][cut] for cut, v in on_meter["source_material"].items()}
        delta["release_including_internal_collector"] = (on_meter["release_material_plus_retained_storage"]
                                                        -off_meter["release_material_plus_retained_storage"])
        difference[model] = delta
    cuts = ("preparation", "before_source_service", "release", "release_including_internal_collector")
    for model, expected in (("site", [0,0,-2,0]), ("bond", [0,1,0,1])):
        require([difference[model][cut] for cut in cuts] == expected, "Changed regional balance")

    # A conserved charge can contribute an undetermined offset to the inferred
    # energy. This family yields exactly the same closed local work strokes.
    core_load = {}
    for name, arm in arms.items():
        core_load[name] = {
            cut: sum(loads[n] for n in (donor, receiver))
            for cut, loads in arm["registered_loads"].items()}
        require(len(set(core_load[name].values())) == 1, "Core load escaped this cut")
    excess_load = core_load["formed"]["release"] - core_load["blank"]["release"]
    offset_examples = [
        {"half_units_per_load": mu, "formed_minus_blank_material_plus_collector":
         difference["site"]["release_including_internal_collector"] + mu*excess_load}
        for mu in (0, 1)]

    # Joining the separate entropy ensemble needs the same seeds and aperture.
    # Its endpoint records suffice for the site meter. A bond meter would also
    # need every incident neighbour at the relevant cut in each seed.
    with np.load(RECORDS, allow_pickle=False) as archive:
        require(list(archive["owners"]) == [donor, receiver], "Different entropy stations")
        eligible = archive["eligible"]
        first_seed = int(archive["first_seed"])
        off, on = archive["rows"][eligible], archive["treated"]
        require(np.all(off[:,:,0] == [0,0]) and np.all(off[:,:,1] == [0,0])
                and np.all(on[:,:,0] == [2,0]) and np.all(on[:,:,1] == [1,1]), "Different switch")
        changed = len(eligible)
        formed_site_changes = np.sum((on[:,:,1].astype(int)-1)**2
                                     - (on[:,:,0].astype(int)-1)**2, axis=1)
        require(np.all(formed_site_changes == -2), "Unexpected regional site change")
    cohort = entropy["level1"]
    require(changed == cohort["corroborated_single_new_seam_repairs"], "Different paired sample")
    fraction = Fraction(changed, cohort["enrolled_unforced_seeds"])
    return {
        "law": "Reciprocal Seam v3", "level": 1, "seed": SOURCE_SEED, "donor_receiver": [donor,receiver],
        "selection": {"isolated_native_births": len(selection), "tested_source_locations": total},
        "input_sha256": hashes, "region": "Owners 1 and 3, the collector, and the optional ballast at 1. In the bond completion the region includes the full three crossing interactions once; the complement excludes them. This is a material region without a calibrated proper-ball identification.",
        "units": "One apparatus gap is two half-units. All reported energies and feeder/weight readings are in half-units unless labelled as bits or gaps. The two load-energy models are distinct completions. Conversion of the gap to joules and identification with physical stress-energy are open.",
        "source_arms": arms, "formed_minus_blank_in_half_gaps": difference,
        "conserved_load_offset_control": {
            "formed_minus_blank_load_units": excess_load, "examples": offset_examples,
            "interpretation": "Adding a fixed energy per unit of sharp load leaves every load-conserving repair work stroke unchanged. A way to weigh the two additional prepared units against the blank, or to couple them to physical stress-energy, is needed to fix this offset."},
        "earlier_boundary": "While the donor waits, exterior station 25 changes from a double to a single. The complementary crossing bond (1,25) initially contributes one half-unit to the blank and zero to the formation. Both contributions vanish before the source service. The complete incident-bond excess changes by one half-unit before the source fires.",
        "added_work_instrument": "On matched sharp histories a reversible transducer puts the formation energy change of the chosen load-energy rule in an inside weight. A second load accepts a complete gap; a half-gap stays in the weight. The unreversed native repair has no archived work pointer.",
        "independent_deposit_control": {
            "protocol": "After the final source contact at rank 36, unload a separate equal-gap feeder at station 25 into a two-level receiver at station 1 or into a matched dummy at 25. The feeder loses the same one-gap quantum in both arms. Read both receivers and the retained inside quantum by transferring it to a fresh test weight on an independent replica. The outside path is the matched sham. The storage registers and transfers are added apparatus.",
            "receipts": import_control(arms),
            "scope": "At fixed native preparation this imports exactly one gap above the exterior-dummy control into the stated region. The ballast is parked after delivery. The native repair and geometry readers have no calibrated stress coupling to this attached load.",
        },
        "matched_entropy_ensemble": {
            "reference_start_seed": first_seed,
            "enrolled_preparations": cohort["enrolled_unforced_seeds"], "treated_preparations": changed,
            "per_treated_site_collector_gain_gaps": 1, "per_treated_material_change_gaps": -1,
            "mean_treatment_minus_blank_gain_in_apparatus_gaps": str(fraction),
            "site_material_plus_collector_mean_contrast": 0,
            "joint_record_entropy_change_nats": cohort["regional_entropy_change_switching_every_eligible_blank_nats"],
            "finite_modular_change_nats": cohort["linear_modular_response_nats"],
            "relative_entropy_remainder_nats": cohort["relative_entropy_remainder_nats"],
            "scope": "The 31 treated seeds have the same terminal site-work balance as the named shot and make up the reported fraction of enrolled trials. They belong to a separate ensemble. No per-seed bond work or per-seed curvature measurement is asserted here.",
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    serial = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(serial == (HERE/"source-balance.json").read_text(), "Source balance differs")
        print("Verified both work meters, the boundary, the independent deposit, and the entropy cohort.")
    else:
        print(serial, end="")
