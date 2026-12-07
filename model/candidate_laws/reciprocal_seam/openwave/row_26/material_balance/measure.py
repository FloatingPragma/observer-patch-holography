"""Read the two local material energies and the boundary load on matched replicas."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
MATERIAL = HERE.parent / "mass_gravity/common_geometry/matter/probe.json"
MATERIAL_SHA = "dce0d589ea822994d962ffd0ffe20e7a5290c13b37e94f9a468d4f3e8df25ca6"
OUT = HERE / "readings.json"
SHOTS = 2**32
SEED = 26073318
# Three panels, two preparations, two parity launches, five distinct binary banks.
EPS = math.sqrt(math.log(2 * 60 / 0.01) / (2 * SHOTS))
I = np.eye(2, dtype=int)
P = np.diag([1, 0])
X = np.array([[0, 1], [1, 0]])
MISMATCH = np.diag([0, 1, 1, 0])
BANKS = {
    "source_left": np.kron(P, I),
    "source_even": np.kron((I + X) / 2, I),
    "guide_inner": np.kron(I, P),
    "guide_even": np.kron(I, (I + X) / 2),
    "different_contact_stocks": MISMATCH,
}


def bracket(value, error):
    return [math.floor((value - error) * 10**7) / 10**7,
            math.ceil((value + error) * 10**7) / 10**7]


def generator_split(apparatus, intact):
    blocks = apparatus["twice_generator"]
    live, parked = [np.array(blocks[k][0], dtype=int) for k in ("intact", "left")]
    # Only the diagonal released load of the contact is switched. Its swap is parked.
    assert np.array_equal(live - parked, 16 * MISMATCH)
    tau_s = int(parked[1, 1] - parked[3, 3])
    tau_g = int(parked[2, 2] - parked[3, 3])
    assert tau_s % 2 == 0 and tau_g % 2 == 0
    s = np.kron(tau_s * P - X, I)
    g = np.kron(I, tau_g * P - X)
    c = live - parked if intact else np.zeros_like(live)
    H = live if intact else parked
    assert np.array_equal(s + g + c + H[3, 3] * np.eye(4, dtype=int), H)
    # Integer matrix equalities for the three instantaneous energy currents.
    def comm(a, b):
        return a @ b - b @ a
    assert not comm(s, g).any()
    assert np.array_equal(comm(H, s), comm(c, s))
    assert np.array_equal(comm(H, g), comm(c, g))
    assert not (comm(H, s) + comm(H, g) + comm(H, c)).any()
    return H / 2, tau_s // 2, tau_g // 2


def panel(row, intact, rng):
    H, source_load, guide_load = generator_split(row["apparatus"], intact)
    contact_load = 8 if intact else 0
    U = expm(-0.5j * H)
    copies = {}
    ideal = {}
    for name, sign in (("upper", -1), ("lower", 1)):
        launch = np.array([0, 1, 0, sign]) / math.sqrt(2)
        psi = U @ launch
        ideal[name] = {key: float((psi.conj() @ obs @ psi).real)
                       for key, obs in BANKS.items()}
        copies[name] = {key: int(rng.binomial(SHOTS, np.clip(prob, 0, 1)))
                        for key, prob in ideal[name].items()}
    def contrast(key):
        return (copies["upper"][key] - copies["lower"][key]) / SHOTS
    source = source_load * contrast("source_left") - contrast("source_even")
    guide = guide_load * contrast("guide_inner") - contrast("guide_even")
    contact = contact_load * contrast("different_contact_stocks")
    es = 2 * EPS * (abs(source_load) + 1)
    eg = 2 * EPS * (abs(guide_load) + 1)
    ec = 2 * EPS * contact_load

    # Held measurement: predict the source energy on its own banks from the
    # one-unit launch contrast, guide and contact, before consulting its readings.
    forecast = 1 - guide - contact
    assert abs(forecast - source) < eg + ec + es
    assert all(abs(copies[arm][key] / SHOTS - val) <= EPS
               for arm, probs in ideal.items() for key, val in probs.items())
    if intact:
        assert abs(1 - guide - source) > eg + es  # omitted energy of the contact
    else:
        assert all(abs(ideal["upper"][b] - ideal["lower"][b]) < 1e-12
                   for b in ("guide_inner", "guide_even"))
        assert min(ideal[arm]["guide_inner"] for arm in ideal) > 0
    return dict(
        source_load=source_load, guide_load=guide_load, contact_load=contact_load,
        counts=copies, work_slope_zero_active_combination=1,
        work_slope_one_active_combination=bracket(1 - contact, ec),
        measured_source=bracket(source, es),
        forecast_source=bracket(forecast, eg + ec), guide_only=bracket(guide, eg),
        measured_contact=bracket(contact, ec), guide_plus_contact=bracket(guide + contact, eg + ec),
        source_forecast_omitting_contact=bracket(1 - guide, eg),
    )


def run():
    raw = MATERIAL.read_bytes()
    assert sha256(raw).hexdigest() == MATERIAL_SHA
    material = json.loads(raw)
    rng = np.random.default_rng(SEED)
    panels = {}
    for name, row in material["panels"].items():
        assert row["apparatus"]["distinct_fine_openings"] == 64
        time = row["local_duration_intervals"][1]
        assert time[0] < 0.5 < time[1]
        aperture = row["apparatus"]
        trials = {s: panel(row, s == "intact", rng) for s in ("intact", "contact_off")}
        intact = trials["intact"]
        assert intact["guide_only"][0] > 0
        if name == "level2":
            assert intact["guide_plus_contact"][1] < 0
        else:
            assert intact["guide_plus_contact"][0] > 0
        panels[name] = dict(
            dimer=aperture["dimer"], guide=aperture["rail_from_inner_to_outer"],
            clock_owner=row["clock_owner"], local_exposure_reading=time, settings=trials,
        )
    return dict(
        release=material["release"], manifests_sha256=material["manifests"],
        generator_and_clock_receipt_sha256=MATERIAL_SHA, shots_per_bank=SHOTS, seed=SEED,
        material_joint_coverage=0.99, probability_halfwidth=EPS, panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    body = json.dumps(run(), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    elif OUT.read_text() != body:
        raise SystemExit("Material energy comparison changed")
    print("Verified three material balances, both boundary assignments and the held source calorimeters.")
