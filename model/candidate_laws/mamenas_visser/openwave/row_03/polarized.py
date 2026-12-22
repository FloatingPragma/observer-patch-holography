"""Direct local spin read on a polarized defect, with the launch device removed."""
import argparse
from hashlib import sha256
import json

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records

from .measure import BOOK_SHOTS, EDGE, HERE, SIGNS, TAU, TERMINAL, angle_of, raw_phi, signed_turn_vector

FILE = HERE / "polarized.json"
SHOTS = 2**20
WAITS = (*range(9), 32, 64, 128)
NAMES = ("x", "y", "z", "stationary_axis")


def launches():
    axis = signed_turn_vector(EDGE, np.sqrt(4 / 3))
    generator = 1j * law.hat(axis / np.linalg.norm(axis))
    spin_plus = (generator @ generator + generator) / 2
    axial = np.zeros((6, 6), dtype=complex)
    axial[3:, 3:] = spin_plus
    return dict(zip(NAMES, [*TERMINAL[:, 2], axial], strict=True))


def signs(source, partner, rng, size):
    records = overlap_records(source, partner, rng, size)["swap_records"]
    return [records[key]["yes"] for key in ("aa", "bb", "ab")]


def detect(source, rng):
    probs = np.einsum("ibkl,lk->ib", TERMINAL, source).real
    if np.min(probs) < -1e-11 or np.max(abs(probs.sum(axis=1) - 1)) > 1e-11:
        raise ValueError("invalid spin probe")
    rows = []
    for p in np.round(probs, 12):
        rows.append(rng.multinomial(SHOTS, p / p.sum()).tolist())
    return rows


def release(rng):
    starts = launches()
    arms = {"native": starts.copy(), "inverse": starts.copy()}
    mixed = TAU
    partner = law.SECTORS[0] / 3
    appointments, bookings = {}, []
    for n in range(WAITS[-1] + 1):
        if n in WAITS:
            readings = {rule: {name: detect(source, rng) for name, source in states.items()}
                        for rule, states in arms.items()}
            readings["mixed"] = detect(mixed, rng)
            appointments[str(n)] = readings
        if n == WAITS[-1]:
            break
        plus = [signs(source, partner, rng, BOOK_SHOTS // 4) for source in arms["native"].values()]
        pooled = np.sum(plus, axis=0)
        mixed_plus = signs(mixed, partner, rng, BOOK_SHOTS)
        bookings.append({"four_pure": plus, "mixed": mixed_plus})
        gates = law.seam_kraus(EDGE, np.sqrt(np.clip(raw_phi(pooled), 0, 2)))
        mixed_gates = law.seam_kraus(EDGE, np.sqrt(np.clip(raw_phi(mixed_plus), 0, 2)))
        mixed = law.channel(mixed_gates, mixed)
        for rule, operators in (("native", gates), ("inverse", tuple(k.conj().T for k in gates))):
            arms[rule] = {name: law.channel(operators, source) for name, source in arms[rule].items()}
    return {"rolling_swap_plus": bookings, "terminal": appointments}


def spin(counts):
    counts = np.asarray(counts)
    if np.any(counts < 0) or np.any(counts.sum(axis=1) != SHOTS):
        raise ValueError("incomplete four-outcome spin read")
    return counts[:, :3] @ SIGNS / SHOTS


def decode(lab):
    rows = lab["terminal"]
    m = {int(n): {k: spin(v) for k, v in r["native"].items()} for n, r in rows.items()}
    turns = {}
    for rule in ("native", "inverse"):
        turns[rule] = np.column_stack([spin(rows["1"][rule][k]) for k in NAMES[:3]])
    excursions, returns = [], []
    for k in NAMES[:3]:
        peak = max(np.linalg.norm(m[n][k] - m[0][k]) for n in range(1, 9))
        excursions.append(float(peak))
        returns.append(float(min(np.linalg.norm(m[n][k] - m[0][k]) for n in (32, 64, 128))))
    anti = {key: val - val.T for key, val in turns.items()}
    sign_cosine = np.vdot(anti["native"], anti["inverse"]) / (
        np.linalg.norm(anti["native"]) * np.linalg.norm(anti["inverse"]))
    return {"one_completion_angle": angle_of(turns["native"]),
            "largest_displacement_first_eight_by_launch": excursions,
            "closest_long_return_by_launch": returns,
            "native_inverse_directed_cosine": float(sign_cosine),
            "largest_axial_displacement": float(max(np.linalg.norm(r["stationary_axis"] - m[0]["stationary_axis"])
                                                   for r in m.values())),
            "largest_mixed_spin_norm": float(max(np.linalg.norm(spin(r["mixed"])) for r in rows.values()))}


def check(labs):
    summaries = [decode(lab) for lab in labs]
    # Each signed spin average lies in [-1,1]. Bound every native/inverse axis of both runs.
    bound = np.sqrt(2 * np.log(2 * 2 * len(WAITS) * 3 * 9 / .01) / SHOTS)
    for result in summaries:
        returning = [peak > .1 and peak - home > 4 * np.sqrt(3) * bound
                     for peak, home in zip(result["largest_displacement_first_eight_by_launch"],
                                           result["closest_long_return_by_launch"], strict=True)]
        if sum(returning) < 2 or result["native_inverse_directed_cosine"] > -.95:
            raise ValueError("the direct periodic/discriminating spin read failed")
        if result["largest_mixed_spin_norm"] > np.sqrt(3) * bound:
            raise ValueError("mixed source produced a resolved local spin")
    return summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--read", action="store_true")
    args = parser.parse_args()
    if args.read:
        print(json.dumps(check(json.loads(FILE.read_text())["labs"]), indent=2))
        return
    seeds = (31604, 41704)
    data = {"design_sha256": sha256((HERE / "POLARIZED_RELEASE.md").read_bytes()).hexdigest(),
            "seeds": list(seeds), "shots": SHOTS, "pooled_booking_shots": BOOK_SHOTS,
            "layout": "four_pure x,y,z,stationary_axis; SWAP aa,bb,ab; terminal axis x,y,z then -1,0,1,other",
            "labs": [release(np.random.default_rng(seed)) for seed in seeds]}
    check(data["labs"])
    if args.record:
        with FILE.open("x") as out:
            json.dump(data, out, indent=1, allow_nan=False)
            out.write("\n")
    elif data != json.loads(FILE.read_text()):
        raise SystemExit("polarized releases differ from saved evidence")
    print("Direct polarized spin records reproduce in both material runs.")


if __name__ == "__main__":
    main()
