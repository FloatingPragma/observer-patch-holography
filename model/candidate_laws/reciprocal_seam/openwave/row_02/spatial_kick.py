"""Read a phase step between the two occupied sites of each L202 heralded pair."""

import argparse
from functools import cache
import json
import math
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp

from .common_port import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from .herald import quiet_return, require, single_pair_laws

HERE = Path(__file__).resolve().parent
CORE_SHA = "84566dd88ef865138545aef059b21edd321a3e1560a148ca81bfe10868575e1a"
ANGLES = (0, 1, -1, 2, -2)  # multiples of pi/6
TRIALS = 65536  # independent, conditioned on the partner's upper herald


def phase(angle):
    return sp.cos(angle) + sp.I * sp.sin(angle)


def left_probability(vector):
    return sp.simplify(sp.expand_complex(abs(vector[2]) ** 2))


def circuit():
    # Native weak basis UU, UL, LU, LL. L denotes LU, i.e. the left site is lower.
    # The inverse pi/4 birth rotation splits L equally over L and R=UL.
    left, right = sp.eye(4)[:, 2], sp.eye(4)[:, 1]
    splitter = sp.eye(4)
    splitter[1:3, 1:3] = sp.Matrix([[1, 1], [-1, 1]]) / sp.sqrt(2)
    charge = sp.diag(0, -1, -1, -2)
    require(splitter.H * splitter == sp.eye(4) and splitter * charge == charge * splitter,
            "Invalid charge-balanced split")
    require(splitter * left == (left + right) / sp.sqrt(2) and splitter ** 2 * left == right,
            "Wrong split or driven transfer control")
    # On singles, onsite imbalance vanishes; every incident complementary bond
    # vanishes too, even when an outside station is itself vacant or double.
    for outside in product(range(3), repeat=4):
        loads = (1, 1)
        neighbours = [(1, 1)] + [(1, q) for q in outside]
        require(sum((q - 1)**2 for q in loads) == 0
                and sum({a, b} == {0, 2} for a, b in neighbours) == 0,
                "Sharp-load work depends on code orientation")
    laws = {}
    for n in ANGLES:
        angle = n * sp.pi / 6
        # Act only if the RIGHT endpoint has its lower weak code.
        drive = sp.diag(1, phase(angle), 1, phase(angle))
        require(drive * charge == charge * drive, "Changed total charge")
        state = drive * splitter * left
        p_left = left_probability(state)
        require(p_left == sp.S.Half, "Location changed under the phase step")
        panels = {"free_left": p_left}
        for name, reference in (("cosine_left", 0), ("sine_left", sp.pi/2)):
            analyzer = splitter.H * sp.diag(1, phase(-reference), 1, phase(-reference))
            probability = left_probability(analyzer * state)
            require(sp.simplify(probability - (1 + sp.cos(angle-reference))/2) == 0,
                    "Independent analyzer sign or fringe differs")
            panels[name] = probability
        laws[n] = panels
    return laws


@cache
def check_recorded_return(peer_load):
    # Contract the actual write, recorded contrast projector, and unwrite.
    # Test all 49 output components, including amplitudes outside the two paths.
    inputs = list(product(range(len(LOADS)), repeat=2))
    columns = [charged_write(a, b) for a, b in inputs]
    for index, (code, peer) in enumerate(inputs):
        if code not in (WEAK_UP, WEAK_DOWN) or LOADS[peer] != peer_load:
            continue
        retained = {key: amplitude for key, amplitude in columns[index].items()
                    if key[1] == 1 - peer_load}
        for output, column in enumerate(columns):
            amplitude = sum(sp.conjugate(column.get(key, 0)) * value for key, value in retained.items())
            require(amplitude == int(output == index), "Quiet contact changed a spatial path")


def certify_flow(pair):
    services = [receipt for history in pair["later_contacts_by_endpoint"] for receipt in history]
    for receipt in services:
        check_recorded_return(receipt["peer_load"])
    # Both paths are basis columns fixed with amplitude +1 at every service.
    # Linearity preserves their relative phase and gives zero crossing amplitude.
    return len(services)


def measure(pair, panel, generator):
    require(len(pair["endpoints"]) == 2 and pair["endpoints"][0] < pair["endpoints"][1],
            "Unexpected endpoint ordering")
    order = [DOUBLE if q == 2 else VACANT for q in pair["formation_loads"]]
    require(set(order) == {DOUBLE, VACANT} and
            single_pair_laws(order)["formed"][1, 0] == sp.S.Half,
            "Upper partner herald fails on this strict birth")
    for later in pair["later_contacts_by_endpoint"]:
        require(len(later) == 2 and all(c["own_load"] == 1 and c["decision"] == "quiet"
                                       and c["rank"] > pair["formation_rank"] for c in later),
                "Selected birth lost its four quiet services")
    services = certify_flow(pair)
    counts = {n: {key: int(generator.binomial(TRIALS, float(p))) for key, p in row.items()}
              for n, row in panel.items()}
    # Reuse no held-out draw. Double the phase via z(2a)=z(a)^2 for calibrated
    # analyzers; signed fringe coordinates are z=(2 Pc-1)+i(2 Ps-1).
    heldout = {}
    # 30 empirical proportions over both pairs and all panels. Two-sided
    # Hoeffding + union bound supplies simultaneous confidence at least 99%.
    halfwidth = math.sqrt(math.log(2 * 30 / 0.01) / (2 * TRIALS))
    z_error = 2 * math.sqrt(2) * halfwidth
    prediction_radius = (2 * z_error + z_error**2) / 2
    for sign in (1, -1):
        z = complex(*(2 * counts[sign][key] / TRIALS - 1
                      for key in ("cosine_left", "sine_left")))
        prediction = z ** 2
        predictions = [(1+prediction.real)/2, (1+prediction.imag)/2]
        for key, predicted in zip(("cosine_left", "sine_left"), predictions, strict=True):
            observed = counts[2*sign][key] / TRIALS
            require(abs(predicted - observed) <= prediction_radius + halfwidth,
                    "Held-out fringe missed its predictive interval")
        heldout[str(2*sign)] = dict(predicted_cosine_then_sine_left=predictions,
                                    observed_left=[counts[2*sign][key] / TRIALS
                                                   for key in ("cosine_left", "sine_left")])
    return dict(endpoints=pair["endpoints"], formation_rank=pair["formation_rank"],
                native_services_proved_identity=services,
                left_counts_by_phase_step=counts, held_out_from_first_magnitude=heldout,
                predicted_probability_halfwidth=prediction_radius,
                observed_probability_halfwidth=halfwidth)


def run():
    core_path = HERE / "core-bookings.json"
    require(sha256(core_path.read_bytes()).hexdigest() == CORE_SHA, "Changed core source")
    core = json.loads(core_path.read_text())
    # W^* P_quiet W is the identity on every single-endpoint vs peer
    # load column. Tensor spectator identities to apply it to the other end
    # of the split pair. The remaining four sharp guards read the same loads
    # in both paths. The conditional coarse record thus also preserves phase.
    quiet_columns = quiet_return()
    laws = circuit()
    seed = 20261202026
    gen = np.random.default_rng(seed)
    return {
        "law": "Reciprocal Seam v3", "core_receipt_sha256": CORE_SHA,
        "preparation": "Added partner-upper herald, balanced split in the charge-minus-one sector, right-site lower-selective phase, four native later quiet services. The phases, split, reference analyzers and driven transfer control are added apparatus on matched replicas.",
        "phase_unit": "pi/6", "training_steps": [0, 1, -1], "held_out_steps": [2, -2],
        "exact_left_probabilities": {n: {k: str(p) for k, p in row.items()} for n, row in laws.items()},
        "native_restoration_quiet_columns": quiet_columns,
        "free_location": "On the two-position sector each intervening coarse service is the identity with its spectator. At every sampled service boundary U† P_L U − P_L=0 and P_R U P_L=P_L U P_R=0. This also holds for a coherent input. A position measurement produces no off-diagonal two-time transitions.",
        "controls": {"two_driven_splits_from_localized_left_right_probability": 1,
                     "undriven_quiet_services_from_localized_left_right_probability": 0,
                     "same_occupancy_site_energy_change": 0, "same_occupancy_bond_energy_change": 0},
        "pointer_scope": "Both sites stay singly occupied during all code operations. All onsite and incident bond terms in the existing sharp-load energy assignments are unchanged by the phase. These changes concern those assignments and the fixed environment across the kick. Preparation, drive and analyzer work are uncalibrated.",
        "mechanical_impulse": None, "kinetic_energy_change": None,
        "mass_shell_check": {
            "conditional_identifications": "Suppose distinct positions separated by d > 0 are assigned p = hbar * theta / d, and the observed zero sharp-load energy change is identified with complete K. These are hypotheses.",
            "residual": "K^2 + 2 E0 K - (pc)^2, in units of (hbar c pi / (6 d))^2",
            "residual_by_phase_step": {n: -(n**2) for n in ANGLES},
            "independently_measured_nonzero_impulse_and_K_pairs": 0,
        },
        "independent_conditional_copies_per_panel": TRIALS, "seed": seed,
        "panels": [measure(pair, laws, gen) for pair in core["selected_pairs"]],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    serial = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        require(serial == (HERE / "spatial-kick.json").read_text(), "Spatial phase result differs")
    else:
        print(serial, end="")
