"""Weigh a tagged stock transferred to a neighbouring vacancy on the Level 202 replay."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import LOADS, VACANT, WEAK_DOWN, WEAK_UP
from ...v3.thermal_probes.work.work_probe import INITIAL_WEIGHT, MAX_WEIGHT, instrument, observed, step, unload
from .core_bookings import HERE, INPUT, INPUT_SHA256, level202_rows, require


def readout(material):
    core_file = HERE / "core-bookings.json"
    core = json.loads(core_file.read_text())
    herald = json.loads((HERE / "herald.json").read_text())
    require(core["run_receipt_sha256"] == INPUT_SHA256 == sha256(INPUT.read_bytes()).hexdigest(),
            "Different Level 202 run")
    require(sha256(core_file.read_bytes()).hexdigest() == herald["input_receipt_sha256"] and
            core["selected_pairs"] == herald["selected_births_and_quiet_contacts"],
            "Herald and transfer use different histories")
    native = level202_rows(material, json.loads(INPUT.read_text()))
    history = observed(lambda offset: native(np.uint64(offset)))

    # Choose A before consulting a weight. Use its first later enrolled neighbour
    # that is still vacant at the primary release and is distinct from the partner.
    birth = core["selected_pairs"][0]
    owner, partner = birth["endpoints"]
    _, source_load, contacts = history(owner)
    require(source_load == 1 and history(partner)[1] == 1, "Expected surviving singles")
    vacancies = [peer for rank, peer, _, _, _ in contacts
                 if rank > birth["formation_rank"] and peer != partner and history(peer)[1] == 0]
    require(bool(vacancies), "No adjacent vacant receiver on this booking")
    receiver = vacancies[0]
    measuring_sites = [owner, receiver]
    load_energy = instrument(history, measuring_sites)
    reports = []
    for model in ("site", "bond"):
        for bias in (0, -2, 2):
            # This added field is local to the destination and acts on its lower
            # weak level. Its chosen energy is in weight half-units.
            def energy(stocks, name):
                return load_energy(tuple(LOADS[s] for s in stocks), name) + bias * (stocks[1] == WEAK_DOWN)

            # The swap acts on the whole stock (including its weak code) and
            # routes the energy change into the finite weight. A basis
            # permutation defines its coherent extension on arbitrary inputs.
            for left, right, weight in product(range(len(LOADS)), range(len(LOADS)), range(MAX_WEIGHT + 1)):
                stocks = (left, right)
                after, w = step(stocks, weight, "swap", energy, model)
                require(step(after, w, "swap", energy, model) == (stocks, weight) and
                        energy(after, model) + w == energy(stocks, model) + weight,
                        "Incomplete work balance or inverse on the finite instrument")

            for label, stock in (("charged", WEAK_DOWN), ("neutral", WEAK_UP), ("empty", VACANT)):
                stocks = (stock, VACANT)
                result, weight = step(stocks, INITIAL_WEIGHT, "swap", energy, model)
                require(result == tuple(reversed(stocks)), "Transfer did not complete")
                if bias == 0:
                    loads = tuple(LOADS[s] for s in stocks)
                    projected = tuple(LOADS[s] for s in result)
                    require(step(loads, INITIAL_WEIGHT, "swap", load_energy, model) == (projected, weight),
                            "Code-carrying lift disagrees with the original sharp-load meter")
                final_weight, click = unload(weight, 0, INITIAL_WEIGHT)
                reports.append({"meter": model, "destination_lower_bias_half_units": bias,
                                "input_at_assay_site": label, "final_assay_site": "empty",
                                "final_receiver": label, "weight_gain_half_units": weight - INITIAL_WEIGHT,
                                "weight_before_unloading": weight, "secondary_load_click": click,
                                "weight_after_unloading": final_weight})
    return {"release": core["release"], "seed": core["seed"], "input_sha256": core["input_sha256"],
            "offset_base": core["native_address_offset_base"], "candidate": owner, "partner": partner,
            "vacant_receiver": receiver, "eligible_vacant_receivers_in_contact_order": vacancies,
            "initial_weight_half_units": INITIAL_WEIGHT, "secondary_gap_half_units": 2,
            "protocol": "Primary contact histories are archived. After release on a replica, an added reversible swap puts the entire tagged stock at a named vacancy. Neutral-tag trials use the opposite partner result. The empty blank prepares two vacancies with the same external environment.",
            "units": "The original site and enrolled-bond energy assignments use the sharp repair reference. An independent frequency for this weight spacing has not been measured.",
            "controls": "Both signs of an added destination energy shift are tested on the charged, neutral and empty preparations. Each bias and energy assignment is checked on all 49 stock columns and all nine weight readings.",
            "results": reports,
            "inference": "An arbitrary spatially uniform energy per lower stock adds the same amount before and after each accepted or rejected swap. Its coefficient cancels from every weight reading, including the biased controls. The experiment measures the energy of relocation in the declared meters."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = readout(args.material)
    if args.verify:
        require(output == json.loads((HERE / "transfer-weight.json").read_text()), "Weight receipt differs")
        print("Verified the tagged transfer, both weight models and the signed controls")
    else:
        print(json.dumps(output, indent=2))
