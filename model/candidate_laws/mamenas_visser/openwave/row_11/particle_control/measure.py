"""Read a heralded neutral excitation over a gate from the level-202 trajectory."""

import argparse
from functools import cache
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import X
from ..seam_search.measure import calibration, spectrum

HERE = Path(__file__).resolve().parent
RINGS = (0, 4, 8, 12)
SEEDS = (2026131729, 2026131779)
SHOTS = 2**23
TOL = 2e-12
ARMS = ("retained_hot", "retained_ground", "separate_delivery_hot")
FAMILY = 1024


def gate_case(cfg, geometry, owner, slot):
    other, back = peer(cfg, 202, owner, slot)
    p, q = geometry(owner)[slot], geometry(other)[back]
    return other, back, p, q, (p, q) if owner < other else (q, p)


def joint_read(rays, hot, separate, turn):
    # The local rung meter retains its outside-sector outcome. Aggregate the
    # three other-sector basis clicks to one outside bin at each endpoint.
    basis = np.eye(6, dtype=complex)
    basis[:, :3] = rays
    early = np.outer(rays[:, int(hot)], rays[:, 0])
    banks = []
    for sign, rotation in ((1, np.eye(6)), (-1, turn)):
        wave = (
            early * sqrt((1 + sign * (not hot)) / 2)
            if separate
            else (early + sign * early.T) / 2
        )
        out = basis.conj().T @ rotation @ wave @ rotation.T @ basis.conj()
        probabilities = abs(out) ** 2
        rows = np.vstack((probabilities[:3], probabilities[3:].sum(axis=0)))
        banks.append(np.column_stack((rows[:, :3], rows[:, 3:].sum(axis=1))))
    measured = np.array(banks)
    expected = np.zeros((2, 4, 4))
    if hot and not separate:
        expected[:, 0, 1] = expected[:, 1, 0] = 0.25
    elif hot:
        expected[:, 1, 0] = 0.5
    else:
        expected[0, 0, 0] = 1
    np.testing.assert_allclose(measured, expected, atol=TOL, rtol=0)
    return expected


def run(protocol):
    cfg = sim.read_protocol(protocol)
    tape_path = HERE.parent / "long_slice" / "wide_trajectory.npz"
    with np.load(tape_path, allow_pickle=False) as tape:
        meta = json.loads(str(tape["metadata"]))
        owners = tuple(int(c) for c in tape["owners"])
        index = {c: i for i, c in enumerate(owners)}
        words, banks, clicks = tape["words"], tape["sign_banks"], tape["click_words"]
    assert (meta["level"], meta["radius"], meta["sweeps"], meta["arm"]) == (
        202,
        16,
        48,
        "native",
    )
    rings = sim.neighborhood(cfg, 202, int(meta["center"]), 16)
    assert set(rings) == set(owners)
    geometry = sim.certified_gateways(cfg, 202)
    draw = sim.wide_draws(202)

    @cache
    def stock(owner, port):
        i = index[owner]
        assert not (int(words[i]) >> port) & 1
        ray = X.astype(complex)
        for step, row in enumerate(banks[:, i]):
            order = range(30) if step % 2 == 0 else reversed(range(30))
            for j in order:
                a, b = law.LABELLING[j]
                if port in (a, b):
                    ray = sim.rotation(a, b, int(row[j]).bit_count()) @ ray
            if port in geometry(owner):
                slot = geometry(owner).index(port)
                _, _, _, _, ordered = gate_case(cfg, geometry, owner, slot)
                ray = sim.rotation(*ordered, int(row[30 + slot]).bit_count()) @ ray
        np.testing.assert_allclose(np.vdot(ray, ray), 1, atol=TOL, rtol=0)
        p = np.clip(1 - abs(ray[0]) ** 2 - abs(ray[3]) ** 2, 0, 1)
        thresholds = draw(47, sim.READER, 0, (owner,), 24).reshape(2, 12)[:, port]
        np.testing.assert_array_equal(thresholds < p, (clicks[-1, i] >> port) & 1)
        return ray

    def select(ring):
        for owner in owners:
            if rings[owner] != ring:
                continue
            for slot in range(3):
                other, back, p, q, order = gate_case(cfg, geometry, owner, slot)
                if (
                    other not in index
                    or (
                        (int(words[index[owner]]) >> p)
                        | (int(words[index[other]]) >> q)
                    )
                    & 1
                ):
                    continue
                mask = int(banks[-1, index[owner], 30 + slot])
                m = mask.bit_count()
                if m and spectrum(*order, m)[0][1] > TOL:
                    np.testing.assert_array_equal(
                        banks[:, index[owner], 30 + slot],
                        banks[:, index[other], 30 + back],
                    )
                    return owner, p, other, q, (*order, m), mask
        return None

    labs = [np.random.default_rng(seed) for seed in SEEDS]
    radius = sqrt(log(2 * FAMILY / 0.01) / (2 * SHOTS))
    rows = []
    for ring in RINGS:
        choice = select(ring)
        if choice is None:
            rows.append(
                {
                    "source_owner_distance": ring,
                    "refusal": "no active sector-zero gate in the ring",
                }
            )
            continue
        owner, p, other, q, case, mask = choice
        rays, gap = spectrum(*case)[0]
        turn = sim.rotation(*case)
        born = abs(rays.conj().T @ stock(owner, p)) ** 2
        receive = abs(rays.conj().T @ stock(other, q)) ** 2
        held = {
            "source_owner_distance": ring,
            "source": [str(owner), p],
            "receiver": [str(other), q],
            "gate": case,
            "shared_sweep48_mask": mask,
            "first_gap_radians_per_booked_tick": gap,
            "stations": [],
        }
        for rng in labs:
            clock = calibration(case, rng)["clear_marked_readings"][0]
            station = {"clock": clock, "arms": {}}
            for arm in ARMS:
                hot = arm != "retained_ground"
                admission = float(born[int(hot)] * receive[0])
                expected = joint_read(rays, hot, arm.startswith("separate"), turn)
                bins = np.r_[1 - admission, admission * expected.ravel()]
                counts = rng.multinomial(SHOTS, bins)
                assert np.max(abs(counts / SHOTS - bins)) <= radius
                signed = counts[1:].reshape(2, 4, 4)
                success = int(signed[:, 0, 1].sum())
                arrived = success / SHOTS
                admitted = SHOTS - int(counts[0])
                lower_conditional = (
                    max(
                        0.0,
                        success / admitted
                        - sqrt(log(2 * FAMILY / 0.01) / (2 * admitted)),
                    )
                    if admitted
                    else 0.0
                )
                station["arms"][arm] = {
                    "admission_probability": admission,
                    "refusals": int(counts[0]),
                    "terminal_sign_source_rung_receiver_rung": signed.tolist(),
                    "source_ground_receiver_one": success,
                    "rate_per_start_lower_99": max(0.0, arrived - 2 * radius),
                    "rate_per_admission_lower_99": lower_conditional,
                }
            held["stations"].append(station)
        rows.append(held)
    measured = [row for row in rows if "stations" in row]
    hot = [
        station["arms"]["retained_hot"]
        for row in measured
        for station in row["stations"]
    ]
    controls = [
        station["arms"][arm]
        for row in measured
        for station in row["stations"]
        for arm in ARMS[1:]
    ]
    assert any(a["rate_per_start_lower_99"] > 0 for a in hot)
    assert all(a["source_ground_receiver_one"] == 0 for a in controls)
    assert len(rows) * len(labs) * len(ARMS) * 34 <= FAMILY
    summary = {
        "enrolled_rings": len(measured),
        "refused_rings": len(rows) - len(measured),
        "retained_hot_transfers": sum(a["source_ground_receiver_one"] for a in hot),
        "retained_hot_admitted": sum(SHOTS - a["refusals"] for a in hot),
        "retained_hot_starts": SHOTS * len(hot),
        "control_transfers": 0,
        "hot_banks_with_resolved_transfer_per_admission": sum(
            a["rate_per_admission_lower_99"] > 0 for a in hot
        ),
        "min_transfer_rate_per_start_lower_99": min(
            a["rate_per_start_lower_99"] for a in hot
        ),
    }
    return {
        "summary": summary,
        "wide_trajectory_sha256": sha256(tape_path.read_bytes()).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "seeds": SEEDS,
        "starts_per_bank": SHOTS,
        "rows": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    data = (json.dumps(result, indent=2, allow_nan=False) + "\n").encode()
    file = HERE / "results.json"
    if args.write:
        with file.open("xb") as out:
            out.write(data)
    elif file.read_bytes() != data:
        raise ValueError("Level-202 particle control differs from the saved records")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
