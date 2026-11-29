"""Two outcomes of a local product instrument certify a booked two-port service."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release import channel
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release import flight


HERE = Path(__file__).resolve().parent
D = channel.D
FLAT = np.ones(D) / math.sqrt(D)
SOURCE = "2ce7905b302b3aa413e95aabb8b6e3c838082e41"
ARCHIVE = HERE.parent / "independent_release/records.json"


def readings(operators, target):
    """Both local label returns, and the two local flat-ray clicks on a fresh input."""
    gram = sum(k.conj().T @ k for k in operators)
    np.testing.assert_allclose(gram, np.eye(D), atol=3e-13, rtol=0)
    np.testing.assert_allclose(target.conj().T @ target, np.eye(D), atol=3e-13, rtol=0)
    labels = np.zeros(D)
    flat = 0.0
    for k in operators:
        delivered = target.conj().T @ k
        labels += abs(np.diag(delivered))**2
        flat += abs(np.vdot(FLAT, delivered @ FLAT))**2
    return labels, float(flat)


def contact_bound(label_miss, flat_miss):
    """Upper bound on half the diamond distance for independently calibrated inputs and readers."""
    if not 0 <= label_miss <= 1 or not 0 <= flat_miss <= 1:
        raise ValueError("miss probabilities must lie in [0,1]")
    # 1 - sqrt(1-e) evaluated without loss at e near zero.
    flat_defect = flat_miss / (1 + math.sqrt(1 - flat_miss))
    return min(1.0, (1 + math.sqrt(D)) * math.sqrt(D * label_miss)
               + math.sqrt(2 * D * flat_defect))


def report(operators, target):
    labels, flat = readings(operators, target)
    values = np.append(labels, flat)
    if min(values) < -2e-13 or max(values) > 1 + 2e-13:
        raise ArithmeticError("invalid product-return probability")
    # Rounding is for portable displayed probabilities, never a finite-count observation.
    return {"both_labels_return_given_launch_lexicographic": labels.round(12).tolist(),
            "uniform_pair_return": round(float(np.mean(labels)), 12),
            "both_flat_click": round(flat, 12)}


def control_arms(edge, target):
    native = channel.process_inputs(edge, True, "native")
    flip = np.eye(D)
    flip[D // 2, D // 2] = -1
    # Unitary level transfer to the other local triplet, outside the detector's code.
    left_sector_swap = np.kron(np.roll(np.eye(6), 3, axis=0), np.eye(6))
    arms = {"address_swap": [channel.SWAP @ k for k in native],
            "one_joint_label_phase": [k @ flip for k in native],
            "left_sector_transfer": [left_sector_swap @ k for k in native]}
    for name in ("quarter_exchange", "coherent_half_exchange", "sector_erasure"):
        arms[name] = channel.process_inputs(edge, True, name)
    return {name: report(operators, target) for name, operators in arms.items()}


def counting_forecast(settings):
    shots = 2**33
    alpha = .01 / (2 * settings)
    upper = -math.expm1(math.log(alpha) / shots)
    delta = contact_bound(upper, upper)
    drift = 2 * 150 * delta
    return {"kind": "Design calculation conditional on zero failures; no trials acquired",
            "familywise_confidence": .99, "settings": settings, "banks_per_setting": 2,
            "hypothetical_iid_trials_per_bank": shots, "upper_miss_in_each_bank": upper,
            "one_contact_half_diamond_upper": delta, "two_copy_drift_through_150": drift,
            "ideal_launch_home_lower": 1 - drift, "ideal_launch_host_upper": 2/3 + drift}


def archived_launch_forecast(settings):
    archive = json.loads(ARCHIVE.read_text())
    lots = [row for lab in archive["labs"] for row in lab["flights"]]
    radius = archive["simultaneous_terminal_probability_radius"]
    if radius != flight.RADIUS:
        raise ValueError("archived terminal coverage differs from the source")
    home, hosts = [], []
    for row in lots:
        launch = row["panels"][0]["readers"]["native"]["swap_plus"]
        source = row["unsealed_source_edge"][0]
        if flight.address(launch) != source:
            raise ValueError("archived launch is unresolved")
        sector = row["source_sector"]
        eta = channel.upper_error(sector["any_other"], archive["source_shots_per_lot"], .001 / len(lots))
        allowance = radius + 4 * math.sqrt(eta)
        shots = archive["swaps_per_port_and_clicks_per_meter"]
        home.append(launch[source] / shots - allowance)
        hosts.append(max(count for i, count in enumerate(launch) if i != source) / shots + allowance)
    low, high = min(home), max(hosts)
    if not high < flight.THRESHOLD < low:
        raise ValueError("archived launch intervals fail to resolve the address even at perfect contact")
    banks = len(archive["labs"]) * 2 * settings
    alpha = .004 / banks

    def terminal(trials):
        miss = -math.expm1(math.log(alpha) / trials)
        drift = 300 * contact_bound(miss, miss)
        return {"trials_per_bank": trials, "one_sided_miss_upper": miss,
                "worst_home_lower": low - drift, "worst_host_upper": high + drift}

    def separates(trials):
        result = terminal(trials)
        return result["worst_host_upper"] < flight.THRESHOLD < result["worst_home_lower"]

    lower, upper = 0, 1
    while not separates(upper):
        upper *= 2
    first_power = upper
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if separates(middle):
            upper = middle
        else:
            lower = middle
    return {"kind": "Archived simulated launches; all new contact banks hypothetical, conditional on zero misses",
            "lots": len(lots), "contact_banks": banks, "bookings": 150,
            "familywise_risk": {"launch_and_terminal_scans": .005, "source_sector": .001, "contact_returns": .004},
            "launch_home_lower_including_sector_allowance": low,
            "launch_host_upper_including_sector_allowance": high, "at_two_to_33": terminal(2**33),
            "smallest_equal_size_for_this_bound": terminal(upper),
            "one_trial_below": terminal(lower), "first_sufficient_power_of_two": terminal(first_power)}


def run():
    settings = []
    for edge in channel.EDGES:
        for active in (False, True):
            local = channel.reference_turn(edge, active)[:, :3]
            target = np.kron(local, local)
            native = channel.process_inputs(edge, active, "native")
            settings.append({"edge": list(edge), "active": active, **report(native, target)})
    edge = channel.EDGES[0]
    local = channel.reference_turn(edge, True)[:, :3]
    sources = {"candidate.py": Path(law.__file__), "independent_release/channel.py": Path(channel.__file__),
               "independent_release/ReleaseBound.lean": HERE.parent / "independent_release/ReleaseBound.lean",
               "independent_release/records.json": ARCHIVE,
               "independent_release/flight.py": Path(flight.__file__),
               "two_readings/DESIGN.md": HERE / "DESIGN.md"}
    return {"schema": "mv.row04.two-product-readings.1",
            "kind": "Finite-model outcome probabilities evaluated to 12 decimals; no detector draws",
            "nominated_source": SOURCE,
            "sha256": {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in sources.items()},
            "ordered_native_settings": settings,
            "control_setting": {"edge": list(edge), "active": True},
            "controls": control_arms(edge, np.kron(local, local)),
            "finite_count_forecast": counting_forecast(len(settings)),
            "archived_launch_count_forecast": archived_launch_forecast(len(settings))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "results.json"
    data = run()
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_text()) != data:
        raise SystemExit("two-readout receipt differs")
    print(f"{len(data['ordered_native_settings'])} native settings, {len(data['controls'])} controls")
