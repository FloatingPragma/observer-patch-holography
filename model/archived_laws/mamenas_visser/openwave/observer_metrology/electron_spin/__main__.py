"""Replay the rotation-character and field-reversal readings of both stations."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service import detectors
from model.experiments.mamenas_visser_family_measurements.family_hypotheses.charged_leptons import __main__ as heat
from . import angular


HERE = Path(__file__).resolve().parent
ROLES = HERE.parent / "electron_roles/results.json"
ROLE_HASH = "84b0f2df846e648099a739a981e0f1ce3d3c3e4382d1e3f5d1ebe389196d30a6"
CYCLIC_HASH = "440378f9c1b876845605450a370220c61eb48afe30c1e47c6a3c6c52131f460b"
SEEDS = (731381, 731393)
N = 2**22
BUDGET = 4096
ALPHA = 0.01


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def source():
    if digest(ROLES) != ROLE_HASH or digest(heat.PRIOR) != CYCLIC_HASH:
        raise ValueError("An enrolled source receipt changed")
    roles = json.loads(ROLES.read_bytes())
    orders = [p["compatible_orders"] for p in roles["panels"]
              if p["arm"] == "matched_return" and p["chart"] == "L13"]
    if not orders or len(orders[0]) != 1 or any(o != orders[0] for o in orders):
        raise ValueError("Observers did not select a unique terminal charged tag")
    tag = orders[0][0][0]
    prior = json.loads(heat.PRIOR.read_bytes())
    z = heat.source_words(prior)["L13"][tag]
    rotation = detectors.gate(prior["stock_bookings"]["64"]["contrast"])
    axis = Rotation.from_matrix(rotation).as_rotvec()
    _, vectors = np.linalg.eigh(1j * law.hat(axis / np.linalg.norm(axis)))
    stops = []
    for tape in prior["clock_words"]:
        period, index = divmod(64 - 1, sum(tape))
        stops.append(int(period * len(tape) + np.flatnonzero(np.cumsum(tape) == index + 1)[0] + 1))
    return tag, float(abs(z)**128), vectors[:, 2], stops


def draw(rng, survival, mean):
    if not 0 < survival <= 1 or abs(mean) > 1 + 1e-11:
        raise ValueError("Invalid terminal probability")
    m = np.clip(mean, -1, 1)
    probabilities = [survival * (1 + m) / 2, survival * (1 - m) / 2, 1 - survival]
    return rng.multinomial(N, probabilities).tolist()


def signed(counts):
    a, b, refused = counts
    returned = a + b
    if returned + refused != N or not returned:
        raise ValueError("Missing original launches")
    radius = math.sqrt(2 * math.log(2 * BUDGET / ALPHA) / returned)
    return (a - b) / returned, radius


def reading(value, radius):
    return {"estimate": round(float(value), 8), "interval": [
        math.floor((value - radius) * 1e8) / 1e8, math.ceil((value + radius) * 1e8) / 1e8]}


def spin_counts(rng, survival, menu, arms):
    weights = np.array([[row["character"], -row["character"]] for row in menu]) / 60
    selected = np.array([row["angle_degrees"] == 72 for row in menu])
    identity = next(i for i, row in enumerate(menu) if row["angle_degrees"] == 0)
    measured = {}
    for label, (means, held) in arms.items():
        tables = [[draw(rng, survival, m) for m in pair] for pair in means]
        banks = np.array([[signed(row) for row in pair] for pair in tables])
        value, radius = banks[:, :, 0], banks[:, :, 1]
        intermediate = draw(rng, survival, held)
        measured[label] = {
            "lift_counts": tables, "half_step_counts": intermediate,
            "doublet_weight": reading(np.sum(weights * value), np.sum(abs(weights) * radius)),
            "full_turn": reading(*banks[identity, 1]), "mean_72_degrees": reading(
                value[selected, 0].mean(), radius[selected, 0].mean()),
            "held_36_degrees": reading(*signed(intermediate)),
        }
    return measured


def quadratures(rng, survival, visibility):
    counts = [draw(rng, survival, z) for z in (visibility.real, visibility.imag)]
    (x, dx), (y, dy) = map(signed, counts)
    radius = math.hypot(dx, dy)
    if radius >= math.hypot(x, y):
        raise ValueError("The angular measurement is unresolved")
    phase = math.atan2(y, x)
    phase_radius = math.asin(radius / math.hypot(x, y))
    if abs(phase) + phase_radius >= math.pi:
        raise ValueError("Phase winding is ambiguous")
    return {"XY_counts": counts, "phase": reading(phase, phase_radius)}


def field_counts(rng, survival):
    records = {}
    for name, gain in (("disconnected", 0), ("coupled_control", 1)):
        settings = {}
        for flux in (-1, 1):
            for local in (-1, 0, 1):
                angle = local * math.pi / 4 * gain
                charge_phase = np.exp(-1j * flux * math.pi / 3)
                # Transverse spin before application. Trace over spin in the path meter.
                path = charge_phase * np.cos(angle / 2)
                settings[f"{flux},{local}"] = {
                    "path": quadratures(rng, survival, path), "spin": quadratures(rng, survival, np.exp(1j*angle))}
        def difference(high, low, meter, span):
            plus, minus = (settings[k][meter]["phase"] for k in (high, low))
            return {"estimate": round((plus["estimate"] - minus["estimate"]) / span, 8),
                    "interval": [math.floor((plus["interval"][0] - minus["interval"][1]) / span * 1e8) / 1e8,
                                 math.ceil((plus["interval"][1] - minus["interval"][0]) / span * 1e8) / 1e8]}
        records[name] = {
            "settings": settings, "charge_in_loop_units": difference("1,0", "-1,0", "path", 2*math.pi/3),
            "local_spin_gain": difference("1,1", "1,-1", "spin", math.pi/2),
        }
    return records


def run():
    tag, survival, circular, stops = source()
    menu, arms = angular.preparations(circular)
    banks_per_station = len(arms) * (len(menu)*2 + 1) + 2*2*3*4
    if 2 * banks_per_station > BUDGET:
        raise ValueError("Simultaneous counting budget exceeded")
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        labs.append({"rotations": spin_counts(rng, survival, menu, arms), "field": field_counts(rng, survival)})
    return {"schema": "mv.electron.spatial-and-field.v1", "protocol_sha256": digest(HERE/"PROTOCOL.md"),
            "daughter_sha256": ROLE_HASH, "source_sha256": CYCLIC_HASH, "source_chart": "L13", "mesh": 64,
            "selected_tag": tag, "accepted_ticks": 64, "opportunities": stops, "starts_per_setting": N,
            "banks_per_station": banks_per_station, "simultaneous_confidence": 1-ALPHA, "seeds": list(SEEDS),
            "menus_in_order": menu, "labs": labs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    path = HERE / "results.json"
    if args.check:
        if json.loads(path.read_bytes()) != data:
            raise SystemExit("The recorded angular or field comparisons differ from replay")
    else:
        path.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print(f"Reproduced all {2*data['banks_per_station']} angular and field settings on charged tag {data['selected_tag']}.")


if __name__ == "__main__":
    main()
