"""Try to empty a tagged endpoint using a neutral reference and the strict-write adjoint.

Run from the RER checkout with
python -m model.candidate_laws.reciprocal_seam.openwave.row_02.tagged_energy --verify
"""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT
from .common_port import strict_components
from .herald import quiet_return, require
from ...v3.thermal_probes.work.work_probe import INITIAL_WEIGHT, trial


HERE = Path(__file__).resolve().parent
UP, DOWN = sp.eye(2)[:, 0], sp.eye(2)[:, 1]


def conditional_endpoint(order, herald):
    """Trace the actual birth collar and condition on the higher-address partner."""
    projected = sp.zeros(2)
    for vec in strict_components(*order).values():
        endpoint = vec.reshape(2, 2) * herald.conjugate()
        projected += endpoint * endpoint.H
    weight = sp.trace(projected)
    require(weight == sp.S.Half, "Expected a fair local partner meter")
    return projected / weight


def transducer():
    # Basis 0 = blank collar, vacancy on candidate site, double in reservoir,
    # empty weight. Other 8 = signed (-2) collar coin, two weak singles,
    # weight charged by two half-units. The independent partner is a spectator.
    columns = strict_components(VACANT, DOUBLE)
    returned = sp.eye(9)[:, 0]
    written = sp.Matrix.vstack(sp.zeros(1, 1), columns[0, -2], columns[1, -2])
    # Interchange ONLY the blank input and its exact written vector. The
    # orthogonal complement is assigned identity in this declared apparatus.
    exchange = sp.eye(9) - (returned - written) * (returned - written).H
    require(exchange.H * exchange == sp.eye(9) and exchange * returned == written,
            "Full success/failure extension does not invert the strict column")
    material_site_energy = sp.diag(2, *([0] * 8))
    storage_energy = sp.diag(0, *([2] * 8))
    total = material_site_energy + storage_energy
    require(exchange.H * total * exchange == total, "Site energy and work weight fail balance")
    # Q/e of weak up and down are 0 and -1 in this chart; the double is -1.
    charge = sp.diag(-1, *([0, -1, -1, -2] * 2))
    require(exchange.H * charge * exchange == charge, "Reservoir charge fails balance")
    return exchange, written, returned


def run():
    core_path = HERE / "core-bookings.json"
    core = json.loads(core_path.read_text())
    tags = json.loads((HERE / "herald.json").read_text())
    require(tags["input_receipt_sha256"] == sha256(core_path.read_bytes()).hexdigest() and
            tags["selected_births_and_quiet_contacts"] == core["selected_pairs"],
            "Herald and inverse-repair bookings differ")
    require(quiet_return() == 47, "Free primary return changed")
    exchange, intact, blank = transducer()
    # Existing site-model reference gap = two half-units. The conditional
    # transposition implements the SAME weight shift on the accepted column.
    def site_energy(loads, model):
        require(model == "site", "Undeclared energy completion")
        return sum((q-1)**2 for q in loads)

    cost = trial((1, 1), ["repair"], site_energy, "site")
    source = trial((0, 2), ["repair"], site_energy, "site", initial=0)
    require(cost["weight_half_units"] == [INITIAL_WEIGHT, 0] and
            source["weight_half_units"] == [0, INITIAL_WEIGHT], "Storage calibration changed")

    def measure(rho):
        final = exchange * rho * exchange.H
        p = (blank.H * final * blank)[0]
        require(sp.trace(final) == 1 and exchange * final * exchange.H == rho,
                "Unmeasured return is irreversible or unnormalized")
        return p

    controls = {}
    require(measure(intact * intact.H) == 1 and measure(blank * blank.H) == 0,
            "Intact and reverse controls failed")
    controls["intact_written_singlet_to_vacancy_double_probability"] = "1"
    controls["vacancy_double_to_intact_written_singlet_probability"] = str(
        abs((intact.H * exchange * blank)[0])**2)
    controls["weight_half_units_forward_vacancy_double_to_written"] = source["weight_half_units"]
    controls["forward_secondary_gap_delivery"] = source["secondary_load_excited"]
    controls["weight_half_units_successful_extraction"] = cost["weight_half_units"]

    def response(candidate, coin):
        reservoir = UP * UP.H
        pair = sp.kronecker_product(coin * coin.H, candidate, reservoir)
        return measure(sp.diag(sp.zeros(1), pair))

    coin = (UP + DOWN) / sp.sqrt(2)
    reversed_coin = (UP - DOWN) / sp.sqrt(2)
    results = []
    charged_success = []
    for birth in core["selected_pairs"]:
        order = [DOUBLE if x == 2 else VACANT for x in birth["formation_loads"]]
        rows = {}
        for name, partner in (("upper", UP), ("lower", DOWN)):
            endpoint = conditional_endpoint(order, partner)
            p = response(endpoint, coin)
            require(p == (sp.S.Half if name == "upper" else 0), "Endpoint projection differs")
            require(response(endpoint, reversed_coin) == 0, "Orthogonal collar control passed")
            if name == "upper":
                charged_success.append(p)
            rows[name] = {"herald_probability": "1/2", "candidate_empty_reservoir_double": str(p),
                          "two_singles_retained": str(1-p), "weight_gain_gap_probability": "0",
                          "expected_change_weight_gap_units": str(-p)}
        results.append({"native_offsets_candidate_then_herald": birth["endpoints"],
                        "readings_given_early_herald": rows})
    controls["orthogonal_collar_empty_candidate_probability_both_tags"] = "0"
    controls["uncorrelated_endpoint_empty_candidate_probability_either_tag"] = str(response(sp.eye(2)/2, coin))
    a, b = charged_success
    success_count = [(1-a)*(1-b), a*(1-b) + (1-a)*b, a*b]

    clock_path = HERE.parents[1] / "v3/clocks/frequency-transfer.json"
    clock = json.loads(clock_path.read_text())
    return {
        "law": "Reciprocal Seam v3", "core_receipt_sha256": sha256(core_path.read_bytes()).hexdigest(),
        "protocol": "After primary release use a separately prepared upper single reservoir and coherent -2 signed collar. The added transducer reversibly exchanges the blank vacancy/double column with its exact charged-write image and acts identically on the orthogonal complement. The original herald partner remains untouched. Read both sharp output loads and the weight on every preparation.",
        "domain": "Exact Born probabilities on the two registered births, with the early partner tag and quiet services in herald.json. The neutral reservoir, coherent collar, transducer and work weight are added apparatus. This is an executable finite calculation, not a terminal booking in the archive.",
        "weight": "Adopt the existing site-energy completion sum((load-1)^2) in weight half-units. The incoming two singles have zero site units and the blank vacancy/double has two. A successful extraction uses one gap from the preloaded weight. Failure leaves its weight at one gap.",
        "births": results, "controls": controls,
        "two_independent_local_apparatus": {
            "given_two_upper_heralds_probability_0_1_2_successful_extractions": list(map(str, success_count)),
            "weight_changes_for_0_1_2_successes_in_gap_units": [0, -1, -2],
        },
        "SI_clock_receipt_sha256": sha256(clock_path.read_bytes()).hexdigest(),
        "measured_booked_hand_rate_target_over_reference_99pct":
            clock["target"]["common_target_to_reference_frequency_ratio_intervals"],
        "SI_clock_scope": "The clock dates booked exposure. Converting the weight gap to energy would need an independent weight-to-frequency or work comparison. The present transfer records do not supply it.",
        "charge_ambiguity": "The full transducer preserves total code charge. Adding lambda times total code charge to the energy leaves this transfer balance invariant, while shifting an isolated lower endpoint relative to vacancy. The receiving double carries the same charge and its independent storage cost is essential.",
        "interpretation": "The success flag distinguishes the released lower and upper components. None of these inverse trials raises the weight. The forward control can pay one gap. This conditional balance leaves the positive vacuum-referenced rest energy of the charged endpoint undetermined.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        require(result == json.loads((HERE / "tagged-energy.json").read_text()), "Tagged-energy receipt differs")
        print("Tagged endpoint energy receipt verified")
    else:
        print(json.dumps(result, indent=2))
