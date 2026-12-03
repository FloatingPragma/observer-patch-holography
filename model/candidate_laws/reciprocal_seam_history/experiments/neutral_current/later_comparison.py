"""Clocked follow-up on the changed 13–10 seam, using fresh comparison cohorts.

From RER run python3 -B -m model.candidate_laws.reciprocal_seam_history.experiments.neutral_current.later_comparison
with --output PATH. --table PATH can reuse the verified production table.
"""
import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ....reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ....reciprocal_seam_history.experiments.phase_arrival.replay import graph_distances
from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write

SOURCE = (8, 20)
SITE, PEER = 13, 10
DIM = len(LOADS)
ID = np.eye(DIM)
WEAK = np.diag([int(i in (WEAK_UP, WEAK_DOWN)) for i in range(DIM)])
SHOTS = 16384
DRAW_SEED = 130010


def pair_density(loads):
    """Native strict-write columns with both private coin heads traced out."""
    labels = [DOUBLE if load == 2 else VACANT for load in loads]
    heads = {}
    for (coin, contrast, a, b), amplitude in charged_write(*labels).items():
        vector = heads.setdefault((coin, contrast), np.zeros(DIM*DIM))
        vector[DIM*a+b] += float(amplitude)
    rho = sum(np.outer(v, v) for v in heads.values())
    assert np.isclose(np.trace(rho), 1)
    return rho.reshape(DIM, DIM, DIM, DIM)


def residents(runner, rows):
    """Rebuild the residents from sealed inputs, independent of the old receipts."""
    graph = runner.graph
    initial, mask = rows[:, 0], rows[:, 7]
    ballots = [int.from_bytes(row[14:22].tobytes(), "little") for row in rows]
    edges = [(i, s, int(j)) for i, links in enumerate(graph) for s, j in enumerate(links) if i < j]
    edges.sort(key=lambda edge: tuple(sorted((ballots[edge[0]], ballots[edge[2]]), reverse=True)),
               reverse=True)
    load = initial.copy()
    partners, inputs = {}, {}
    for i, slot, j in edges:
        back = int(runner.reverse[i, slot])
        if not (int(mask[i]) & (1 << slot) and int(mask[j]) & (1 << back)):
            continue
        if {int(load[i]), int(load[j])} == {2, 0}:
            inputs[i, j] = (int(load[i]), int(load[j]))
            partners[i], partners[j] = j, i
            load[i] = load[j] = 1
    # Validate against the archived public reconstruction, only after replay.
    assert np.array_equal(load, rows[:, 1])
    for i, row in enumerate(rows):
        recorded = int(graph[i, row[3]]) if row[2] == 2 else None
        assert recorded == partners.get(i)
    if partners.get(SITE) == PEER:
        rho = pair_density(inputs[PEER, SITE]).transpose(1, 0, 3, 2)
    else:
        marginals = []
        for owner in (SITE, PEER):
            if owner in partners:
                edge = tuple(sorted((owner, partners[owner])))
                dyad = pair_density(inputs[edge])
                marginals.append(np.einsum("abcb->ac", dyad) if edge[0] == owner
                                 else np.einsum("abad->bd", dyad))
            elif initial[owner] == 1:
                marginals.append(np.diag([int(n == 1)/5 for n in LOADS]))
            else:
                basis = ID[VACANT if initial[owner] == 0 else DOUBLE]
                marginals.append(np.outer(basis, basis))
        rho = np.kron(*marginals)
    return rho.reshape(DIM**2, DIM**2), partners


def ready_effect(reference):
    """Pull the native strict pointer back to the resident by W with a known reference."""
    columns = [{key: float(amplitude) for key, amplitude in charged_write(i, reference).items()
                if abs(key[1]) == 2} for i in range(DIM)]
    labels = sorted(set().union(*columns))
    transfer = np.array([[col.get(key, 0) for col in columns] for key in labels]).reshape(len(labels), DIM)
    return transfer.T @ transfer


def prob(rho, effect):
    value = float(np.einsum("ij,ji", rho, effect))
    if not -1e-12 <= value <= 1 + 1e-12:
        raise ValueError("Invalid comparison probability")
    return float(np.clip(value, 0, 1))


def pointers(axis):
    spin = np.zeros((DIM, DIM))
    spin[WEAK_UP:WEAK_DOWN+1, WEAK_UP:WEAK_DOWN+1] = (
        np.diag([1, -1]) if axis == "z" else np.array([[0, 1], [1, 0]]))
    return [(WEAK + sign*spin)/2 for sign in (-1, 1)]


def joint_weak(rho, partners, other_axis):
    # A weak-block comparison at 13 precedes any spin contact at 10. In the
    # vacant arm the full no-joint-read probability is retained; 10 is untouched.
    if prob(rho, np.kron(WEAK, ID)) > 1e-12 and partners.get(PEER) != SITE:
        raise ValueError("Foreign stock in protective custody")
    weights = [prob(rho, np.kron(a, b)) for a in pointers("z") for b in pointers(other_axis)]
    weights.append(max(0, 1-sum(weights)))
    assert np.isclose(sum(weights), 1)
    return weights


def clock_and_meter_copies(readings, arm):
    gap = (5-math.sqrt(5))/2
    records = []
    for service, (loops, parked) in enumerate(((0, False), (1, False), (2, False), (2, True))):
        exposure = 0 if parked else 12*loops
        angle = gap * (math.pi/6) * exposure
        hand = [1/6 + quadrature/(4*math.sqrt(3)) for quadrature in (math.cos(angle), math.sin(angle))]
        # A fresh matched copy and independent detector stream for every choice.
        seeds = np.random.SeedSequence([DRAW_SEED, arm, service]).spawn(len(readings)+2)
        clicks = [int(np.random.default_rng(seed).binomial(SHOTS, p))
                  for seed, p in zip(seeds[:2], hand, strict=True)]
        cosine, sine = (click / SHOTS - 1/6 for click in clicks)
        phase_from_clicks = math.atan2(sine, cosine)
        # Simultaneous Hoeffding box for 16 click rates (both arms, four
        # settings, two quadratures). Enclose the box by a disk and take its
        # angular extent as seen from the origin.
        rate_bound = math.sqrt(math.log(2*16 / 0.05) / (2*SHOTS))
        disk_radius = math.sqrt(2)*rate_bound
        measured_radius = math.hypot(cosine, sine)
        angle_radius = (math.asin(disk_radius/measured_radius)
                        if measured_radius > disk_radius else math.pi)
        counts = {}
        for seed, (name, p) in zip(seeds[2:], readings.items(), strict=True):
            rng = np.random.default_rng(seed)
            counts[name] = rng.multinomial(SHOTS, p).tolist() if isinstance(p, list) else int(rng.binomial(SHOTS, p))
        records.append(dict(hand_only_round_trips=loops, hand_parked=parked, exposure_in_pi_over_six=exposure,
                            hand_probabilities=hand, hand_plus_counts=clicks,
                            measured_hand_phase_radians_principal=phase_from_clicks,
                            simultaneous_95_circular_phase_radius=angle_radius, material_counts=counts))
    return records


def run(runner):
    distance = min(graph_distances(runner.graph, owner)[SITE] for owner in SOURCE)
    slot = list(runner.graph[SITE]).index(PEER)
    back = int(runner.reverse[SITE, slot])
    assert (distance, slot, back) == (3, 0, 2)
    double, single = ready_effect(DOUBLE), ready_effect(WEAK_UP)
    assert np.allclose(double, np.outer(ID[VACANT], ID[VACANT])) and np.allclose(single, 0)
    same_seam = np.diag([int(abs(a-b) == 2) for a in LOADS for b in LOADS])
    arms = {}
    for arm, (left, right) in enumerate(((2, 0), (0, 2))):
        rows = runner.run({SOURCE[0]: (left,-1,-1,-1), SOURCE[1]: (right,-1,-1,-1)})
        for owner in (SITE, PEER):
            if rows[owner, 22] == 1 or np.any(rows[owner, 37:40] != 255) or rows[owner, 45] != 255:
                raise ValueError("Resident already destructively assayed in the original run")
        assert int(rows[SITE, 7]) & (1 << slot) and int(rows[PEER, 7]) & (1 << back)
        # Extra matched copy reads the very same resident with the same
        # reference before the first primary service. The initial state is
        # sharp at both endpoints; no comparison is inserted into settlement.
        assert int(rows[SITE, 0]) == 0 and int(rows[PEER, 0]) == 2
        early_basis = np.kron(ID[VACANT], ID[DOUBLE])
        early_state = np.outer(early_basis, early_basis)
        early_p = prob(early_state, np.kron(double, ID))
        early_draw = np.random.default_rng(np.random.SeedSequence([DRAW_SEED, arm, 10]))
        rho, partners = residents(runner, rows)
        readings = {
            "two_original_residents_ready": prob(rho, same_seam),
            "known_double_against_original_13_ready": prob(rho, np.kron(double, ID)),
            "known_single_against_original_13_ready": prob(rho, np.kron(single, ID)),
            "known_double_against_original_10_ready": prob(rho, np.kron(ID, double)),
            "aligned_weak_outcomes": joint_weak(rho, partners, "z"),
            "perpendicular_weak_outcomes": joint_weak(rho, partners, "x"),
        }
        arms[f"source_{left}_{right}"] = {
            "before_primary_on_fresh_copy": {
                "home_at_13_and_10": [int(rows[SITE, 0]), int(rows[PEER, 0])],
                "known_double_against_13_ready_probability": early_p,
                "known_double_against_13_ready_count": int(early_draw.binomial(SHOTS, early_p)),
            },
            "old_status_at_13_and_10": [int(rows[SITE, 4+slot]>>4), int(rows[PEER, 4+back]>>4)],
            "original_terminal_status": [int(rows[SITE, 22]), int(rows[PEER, 22])],
            "custodied_partner_of_10": partners.get(PEER), "new_pointer_probabilities": readings,
            "locally_clocked_copies": clock_and_meter_copies(readings, arm),
        }
    return {
        "release": "20261201-coupled-v2", "ballot_seed": runner.seed, "untreated_sha256": runner.untreated_hash,
        "kernel_sha256": runner.kernel_hash, "table_sha256": TABLE_HASH, "source": list(SOURCE),
        "target": [SITE, PEER], "gateway_distance": distance, "native_slots": [slot, back],
        "native_ports": [int(runner.ports[SITE, slot]), int(runner.ports[PEER, back])],
        "known_input_loads": list(LOADS), "known_double_reference_ready_by_input_basis": np.diag(double).tolist(),
        "known_single_reference_ready_by_input_basis": np.diag(single).tolist(),
        "joint_weak_outcome_order": ["--", "-+", "+-", "++", "no joint read"],
        "draw_seed": DRAW_SEED, "copies_per_read_setting": SHOTS, "arms": arms,
        "apparatus": "After native settlement and completion of the original bookings, supply a fresh local reservation at the same mutually enrolled physical seam and a blank work collar. Stage a sharp reference at the opposite mouth on a dedicated work stock, leaving the peer home untouched. Query the native contrast-two ready effect against the original resident and release the reference without committing a material write. The location-swapped and original two-resident controls use fresh copies. A separate joint weak read checks the weak block at 13 before any spin read at 10. A vacant result enters as no joint read; otherwise the two endpoints consent to read their original shared pair in its formation frame. Earlier receipts and source labels never select the pointer effect.",
        "clock": "In fresh matched cohorts for observer 13, independently enroll its spatial hand and an isolated clock-only work resource. One pair of pi swaps is a booked 12 units of pi/6 hand exposure. Sample the two native port-zero quadratures with independent readout streams. Holding applies identity to the resident stocks; a separate control parks the hand. Hand probabilities and counts date the readings relative to the start of this additional apparatus. There is no native hand acquisition at 13 in either original run, and no emission or arrival timestamp.",
        "scope": "The target was fixed from the earlier exhaustive seam scan. Source contrast and custody are conditional on its registered 320-observer preparation. Detector samples are repeated calibrated preparations rather than independently selected spheres. This later instrument supplies a local material observation on the same settled seam.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="rs-later-seam-") as directory:
        scratch = Path(directory)
        result = run(NativePreparation(scratch, args.table or build_table(scratch)))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
