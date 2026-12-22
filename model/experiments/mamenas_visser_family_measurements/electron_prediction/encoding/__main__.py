"""Compare quantum numbers and dispersion on one exterior-encoded moving cohort."""

import argparse
import json
from pathlib import Path
from fractions import Fraction

import numpy as np
from scipy.spatial.transform import Rotation

from model.experiments.mamenas_visser_family_measurements.nucleons import (
    sphere,
    measure,
)
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    actions,
)
from model.experiments.mamenas_visser_family_measurements.quarks.__main__ import CLOCK

HERE = Path(__file__).resolve().parent
SHOTS = 2**20
ALPHA = 0.01 / 1024
PHI = 0.90
SIZE = 128
X = np.array([[0.0, 1.0], [1.0, 0.0]])
EYE = np.eye(2)
PATTERNS = json.loads(
    (HERE.parents[4] / "code/defect_particle_classes/results.json").read_text()
)["patterns"]
TABLE = {v["mask"]: {**v, "Q": Fraction(v["Q"])} for v in PATTERNS}
SLOTS = {"minus": (23, 7, 15), "plus": (8, 24, 16)}


def binary(p, rng):
    yes = int(rng.binomial(SHOTS, np.clip(p, 0, 1)))
    v = yes / SHOTS
    radius = np.sqrt(np.log(2 / ALPHA) / (2 * SHOTS))
    return {
        "hits": yes,
        "rate": v,
        "interval": [max(0.0, float(v - radius)), min(1.0, float(v + radius))],
    }


def phase(z, rng):
    records = [binary((1 + s) / 2, rng) for s in (z.real, z.imag)]
    x, y = [2 * s["rate"] - 1 for s in records]
    z0 = float(np.arctan2(y, x))
    delta = float(
        np.arcsin(min(1.0, 2 * np.sqrt(np.log(2 / ALPHA) / SHOTS) / np.hypot(x, y)))
    )
    return {
        "xy_hits": [s["hits"] for s in records],
        "angle": z0,
        "interval": [z0 - delta, z0 + delta],
    }


def signed_charge(z, reference, rng):
    signal = phase(z, rng)
    a, b = signal["interval"]
    c, d = reference["interval"]
    return {
        "pointer": signal,
        "charge": signal["angle"] / reference["angle"],
        "interval": [min(a / c, a / d, b / c, b / d), max(a / c, a / d, b / c, b / d)],
    }


def exchange(v, rng):
    # Two separated rails carry the very same prepared internal mode.
    a = np.r_[v, np.zeros_like(v)]
    b = np.r_[np.zeros_like(v), v]
    columns = np.column_stack([a, b])
    crossed = np.column_stack([b, a])
    overlap = columns.conj().T @ crossed
    even = overlap[0, 0] * overlap[1, 1] + overlap[0, 1] * overlap[1, 0]
    return {
        "odd_CAR_dark": binary((1 - np.linalg.det(overlap).real) / 2, rng),
        "even_exchange_dark": binary((1 - even.real) / 2, rng),
        "single_transfer_reference_dark": binary((1 - overlap[0, 1].real) / 2, rng),
    }


def material(excerpt, port):
    b = sphere.first_word(excerpt)[port]
    u = np.eye(3)
    fired = []
    for a, d, edge, sign in sphere.steps(excerpt):
        if port in (a, d) and sign < 0:
            u = measure.turns(edge, True)[b] @ u
            fired.append(edge)
    val, vec = np.linalg.eig(u)
    k = int(np.argmin(np.angle(val)))
    circular = vec[:, k]
    g = -float(np.angle(val[k]))
    return (
        np.diag([val[k], val[k].conjugate()]),
        g,
        fired,
        float(abs(np.vdot(circular, u @ np.eye(3)[0])) ** 2),
    )


def flight(C, w):
    q = 2 * np.pi * w / SIZE
    gate = C @ (np.cos(2 * q) * EYE - 1j * np.sin(2 * q) * X) @ C
    values, states = np.linalg.eig(gate)
    k = int(np.argmin(np.angle(values)))
    return values[k], states[:, k]


def gap(q, d):
    return float(np.arctan2(np.cos(2 * d) - np.cos(2 * q), np.sin(2 * d)) / 2)


def active_probability(g, w, anti):
    q = 2 * np.pi * w / SIZE
    x = np.sin(2 * q) / np.hypot(np.sin(2 * q), np.sin(2 * g) * np.cos(2 * q))
    return (1 + (1 if anti else -1) * x) / 2


def lift_state(v, anti):
    L, R, _ = SLOTS["plus" if anti else "minus"]
    sign = 1 if anti else -1
    out = np.zeros(32, complex)
    out[L] = (v[0] + sign * v[1]) / np.sqrt(2)
    out[R] = (v[0] - sign * v[1]) / np.sqrt(2)
    return out


def weak_readout(exterior, slots, rng):
    L, _, nu = slots
    # The weak pulse exchanges the two T3 partners at fixed colour occupation.
    after = exterior.copy()
    after[[L, nu]] = after[[nu, L]]
    p = abs(after[nu]) ** 2
    read = binary(p, rng)
    parent_q = int(TABLE[L]["Q"])
    # In the joint receiver the neutral transition translates its pointer by
    # Q_initial - Q_final. The charged survivor reaches the zero bin.
    joint = np.zeros((2, 3), int)
    joint[0, 1] = SHOTS - read["hits"]
    joint[1, 1 + parent_q - int(TABLE[nu]["Q"])] = read["hits"]
    read["charged_neutral_by_pointer_minus_zero_plus"] = joint.tolist()
    return read


def spatial_test(native_vector, encoded_vector, rng):
    # Same physical 72-degree rotation in the two registered vector charts.
    for _, physical, other in actions():
        if np.isclose(np.trace(physical), 1 + 2 * np.cos(2 * np.pi / 5)):
            axis = Rotation.from_matrix(physical).as_rotvec()
            th = np.linalg.norm(axis)
            nx, ny, nz = axis / th
            pauli = np.array([[nz, nx - 1j * ny], [nx + 1j * ny, -nz]])
            lift = np.cos(th / 2) * EYE - 1j * np.sin(th / 2) * pauli
            native = np.vdot(
                native_vector, np.linalg.matrix_power(other, 5) @ native_vector
            )
            spinor = np.vdot(
                encoded_vector, np.linalg.matrix_power(lift, 5) @ encoded_vector
            )
            return {
                "whole_native_vector_dark": binary((1 - native.real) / 2, rng),
                "supplied_spinor_lift_dark": binary((1 - spinor.real) / 2, rng),
            }
    raise ValueError("Missing fifth-turn calibration")


def run():
    excerpt = json.loads(sphere.EXCERPT.read_bytes())
    cohorts = {}
    tapes = json.loads(CLOCK.read_bytes())["specimens"]
    phi = np.diag([np.exp(1j * PHI * float(TABLE[i]["Q"])) for i in range(32)])
    for p in (4, 10):
        C, _, fired, overlap = material(excerpt, p)
        item = {"native_edges": fired, "labs": []}
        for lab_number in (0, 1):
            rng = np.random.default_rng([473551, p, lab_number])
            ref = phase(np.exp(1j * PHI), rng)
            # Independent winding/translation and two-tick clock specify chart units.
            ruler = phase(np.exp(2j * np.pi * 8 / SIZE), rng)
            clo, chi = np.array(ruler["interval"]) * SIZE / (2 * np.pi)
            ks = list(range(int(np.ceil(clo)), int(np.floor(chi)) + 1))
            if len(ks) != 1:
                raise ValueError("Unresolved winding")
            q = 2 * np.pi * ks[0] / SIZE
            e0, _ = flight(C, 0)
            ek, _ = flight(C, ks[0])
            recoil = phase(np.conj(ek) * e0, rng)
            hi, lo = [gap(q, x / 2) for x in recoil["interval"]]
            inferred = gap(q, recoil["angle"] / 2)
            records = {}
            for tag, (L, R, nu) in SLOTS.items():
                anti = tag == "plus"
                measured = {}
                for w in (-5, 0, 5):
                    eigen, v = flight(C, w)
                    v = eigen * v
                    ev = lift_state(v, anti)
                    read = weak_readout(ev, (L, R, nu), rng)
                    predict = sorted(active_probability(h, w, anti) for h in (lo, hi))
                    measured[str(w)] = {
                        "conversion": read,
                        "prediction_from_recoil": predict,
                    }
                    if w == 5:
                        pure = np.eye(32)[nu]
                        rec = {
                            "charge": signed_charge(np.vdot(ev, phi @ ev), ref, rng),
                            "neutral_partner": signed_charge(
                                np.vdot(pure, phi @ pure), ref, rng
                            ),
                            "converted_pointer_units": float(
                                TABLE[L]["Q"] - TABLE[nu]["Q"]
                            ),
                            "exchange": exchange(ev, rng),
                        }
                rec["held_windings"] = measured
                records[tag] = rec
            item["labs"].append(
                {
                    "material_enrollment": binary(overlap, rng),
                    "unit_charge_reference": ref,
                    "winding_reference": ruler,
                    "recoil_two_ticks": recoil,
                    "gap_per_tick": inferred,
                    "gap_interval": [lo, hi],
                    "host_phase": phase(np.conj(C[0, 0]), rng),
                    "signs": records,
                }
            )
            _, vflight = flight(C, 5)
            sample = np.eye(3)[0]
            b = sphere.first_word(excerpt)[p]
            for edge in fired:
                sample = measure.turns(edge, True)[b] @ sample
            item["labs"][-1]["spatial_rotation"] = spatial_test(
                sample, vflight, np.random.default_rng([90081, p, lab_number])
            )
            bits = tapes[lab_number]["traveller_accepted_bits"]
            stop = int(np.flatnonzero(np.cumsum(bits) == 2)[0]) + 1
            plane = np.zeros((SIZE, 2), complex)
            plane[0] = [1 / np.sqrt(2)] * 2
            for tick in bits[:stop]:
                if tick:
                    plane = np.roll(plane @ (EYE + X) / 2, 1, axis=0) + np.roll(
                        plane @ (EYE - X) / 2, -1, axis=0
                    )
            arrivals = np.sum(np.abs(plane) ** 2, axis=1)
            item["labs"][-1]["clock_and_ruler"] = {
                "seed": tapes[lab_number]["interval_echo_seed"],
                "published_prefix": bits[:stop],
                "massless_pulse_arrivals": rng.multinomial(
                    SHOTS, arrivals / arrivals.sum()
                ).tolist(),
            }
        cohorts[str(p)] = item
    return {
        "schema": "oph.mv.exterior_lepton_flight.v1",
        "shots_per_setting": SHOTS,
        "ring_sites": SIZE,
        "charge_angle": PHI,
        "slots_L_R_neutral": SLOTS,
        "familywise_confidence": 0.99,
        "ports": cohorts,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    dest = HERE / "results.json"
    if args.check:
        if data != dest.read_text():
            raise SystemExit("Exterior records differ")
        print("Exterior flight records reproduced.")
    else:
        dest.write_text(data)


if __name__ == "__main__":
    main()
