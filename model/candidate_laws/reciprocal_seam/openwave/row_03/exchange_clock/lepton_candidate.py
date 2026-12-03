"""Time position interference on the LDC's receiver-tagged lower stock."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import laplacian

from ...row_02.defect_comparison.electron_decision.identity import HERE as CANDIDATE
from ...row_02.defect_comparison.electron_decision.identity import read_preparations
from ..local_clock_fringe.attachments import chamber_energy
from ..local_clock_fringe.carried_hand import TICK, station_bank
from ..local_clock_fringe.observer_readout import decode_clock, sample_clock
from .interference import H, IDENTITY, SWAP
from .measure import evolve
from .separation import single_frequency_obstruction

OUT = Path(__file__).with_name("lepton-candidate-readout.json")
SOURCE, PARTNER, RECEIVER = 1431127786, 1431127797, 1431127787
FOOTPRINT = 4293383343
SHOTS = 1 << 18
BOUND = np.sqrt(np.log(2 * 192 / .01) / (2 * SHOTS))


def load_receipts(ldc):
    src = ldc / "science"
    sys.path.insert(0, str(src))
    try:
        from birth_exchange_audit import graph
        from birth_zero_exchange import measure
        release = measure()
    finally:
        sys.path.remove(str(src))
    data = ldc / "docs/LSS/data"
    names = ("compact-cells.json", "birth-vacancy-recoil.json", "birth-zero-exchange.json")
    raw = {name: (data / name).read_bytes() for name in names}
    assert release == json.loads(raw["birth-zero-exchange.json"])
    compact = json.loads(raw["compact-cells.json"])
    case, = [c for c in compact["cases"] if c["id"] == FOOTPRINT]
    route = json.loads(raw["birth-vacancy-recoil.json"])
    assert route["release_geometry_sha256"] == release["geometry_sha256"]
    return release, case, graph(case, compact["internal"], 5), compact["internal"], route["custody"], {
        name: sha256(data).hexdigest() for name, data in raw.items()}


def open_guide(case, geometry, receiving_port, rng):
    size, edges = geometry
    left, right = np.array(edges).T
    adjacency = coo_matrix((np.ones(2 * len(edges), dtype=int), (np.r_[left, right], np.r_[right, left])),
                           shape=(size, size))
    twice_h = laplacian(adjacency).tocsr()
    cell, = [i for i, row in enumerate(case["cells"]) if row["offset"] == RECEIVER]
    port = 12 * cell + receiving_port
    assert port == 13
    # The positive receiving pointer leaves a sharp lower stock at this port.
    launch = np.eye(size)[port]
    delays = np.arange(17) / 2
    hand_counts = sample_clock(rng, delays)
    clock, radius = decode_clock(hand_counts)
    np.testing.assert_allclose(clock[:, 0], clock[:, 1], atol=radius.sum(), rtol=0)
    exact = abs(evolve(twice_h.toarray(), launch, delays))**2
    energies, basis = eigh(twice_h.toarray() / 2)
    blocks = np.split(np.arange(size), np.flatnonzero(np.diff(energies) > 1e-9) + 1)
    energy_groups = []
    for block in blocks:
        space = basis[:, block]
        projected = space @ (space.T @ launch)
        weight = float(projected @ projected)
        if weight > 1e-16:
            energy_groups.append((float(energies[block].mean()), weight))
    gaps = np.array([e for e, _ in energy_groups])
    weights = np.array([w for _, w in energy_groups])
    np.testing.assert_allclose(weights.sum(), 1., atol=2e-13)
    cutoff = float(np.sum(weights**2))
    # For departure from a sharp port, its return amplitude is the sum of
    # weights times phases. Recording the energy index keeps each weight
    # but removes all between-index products from the return probability.
    return_from_sectors = abs(np.exp(-1j * np.outer(delays, gaps)) @ weights)**2
    np.testing.assert_allclose(exact[:, port], return_from_sectors, atol=2e-12, rtol=0)
    mask = np.arange(size) == port
    derivatives = single_frequency_obstruction(twice_h.toarray(), launch.astype(int), mask,
                                                initial_norm_sq=1)
    assert derivatives["second_times_sixth_minus_fourth_squared"] == "245"
    records = []
    for bank, times, row in zip(hand_counts, clock, exact, strict=True):
        counts = rng.multinomial(SHOTS, row / row.sum())
        received = int(counts[port])
        other = int(counts[12 * cell:12 * (cell + 1)].sum()) - received
        label_return = int(rng.binomial(SHOTS, cutoff))
        assert abs(received / SHOTS - row[port]) < BOUND
        assert abs(label_return / SHOTS - cutoff) < BOUND
        records.append({"receiver_clock_clicks_by_slow_fast_and_cosine_sine": bank.tolist(),
                        "receiver_elapsed_by_slow_and_fast": times.tolist(),
                        "counts_at_receiving_port_other_receiver_port_other_cell": [received, other,
                                                                                    SHOTS - received - other],
                        "with_energy_label_return_count": label_return,
                        "predicted_port_return_probability": round(float(row[port]), 12)})
    return {"scope": "Released again from the observed lower arrival, with the original uniform guide left open. "
                     "Energy labels are a supplied control on replicas.",
            "ports": size, "open_seams": len(edges), "recipient_sample_each_appointment": SHOTS,
            "observer_elapsed_error_by_mode": radius.tolist(),
            "distinct_populated_energies": len(energy_groups),
            "constant_phase_erased_port_probability": round(cutoff, 12),
            "single_frequency_obstruction": derivatives, "records": records}


def isolated_chamber(custody, internal, release, rng):
    path = custody["path"]
    assert path[0] == release["pulse_and_pointer"]
    assert path[-1] == [custody["outside_station"], custody["entry_port"]] == [1431127699, 0]
    assert custody["inverse_restores_all_stocks"]
    local = {frozenset(e) for e in internal}
    enrolled = {tuple(tuple(p) for p in (c["from"], c["to"])) for c in custody["gateway_crossings"]
                if c["mutually_enrolled"]}
    for a, b in zip(path, path[1:]):
        assert (frozenset([a[1], b[1]]) in local if a[0] == b[0]
                else tuple(map(tuple, [a, b])) in enrolled)
    assert frozenset([0, 1]) in local
    assert len(path) - 1 == custody["swap_count"] == 15
    swap = expm(-1j * np.pi * H)
    np.testing.assert_allclose(swap, SWAP, atol=2e-14, rtol=0)
    # Move the tag with the full swaps, and keep the register identity. The
    # opposed compact experiment is a comparison on this same delivered stock.
    tags = {tuple(p): int(i == 0) for i, p in enumerate(path)}
    for a, b in zip(map(tuple, path), map(tuple, path[1:])):
        tags[a], tags[b] = tags[b], tags[a]
    assert tags[tuple(path[-1])] == 1 and sum(tags.values()) == 1
    launch = np.diag([1., 0.])
    quarter = expm(-.5j * np.pi * H)
    parked = quarter @ launch @ quarter.conj().T
    flipped = swap @ parked @ swap.conj().T
    np.testing.assert_allclose((parked + flipped) / 2, IDENTITY / 2, atol=2e-14)
    np.testing.assert_allclose(np.diag(parked), np.diag(flipped), atol=2e-14)
    pulses = (0, 1, 3, 6, 9, 12)
    clocks = station_bank(rng, {str(p): p for p in pulses}, (path[-1][0], RECEIVER))["decoded_records"]
    records = []
    for p in pulses:
        t = p * TICK
        u = expm(-1j * t * H)
        probs = [float((u @ state @ u.conj().T)[0, 0].real) for state in (launch, parked, flipped)]
        np.testing.assert_allclose(probs, [(1 + np.cos(t)) / 2, (1 - np.sin(t)) / 2,
                                           (1 + np.sin(t)) / 2], atol=2e-14, rtol=0)
        counts = rng.binomial(SHOTS, np.clip(probs, 0, 1))
        records.append({"observer_hands": clocks[str(p)],
                        "home_port_clicks_in_direct_parked_midpoint_swapped_midpoint": counts.tolist(),
                        "pooled_midpoint_home_clicks": int(counts[1:].sum())})
    probabilities = np.array([r["home_port_clicks_in_direct_parked_midpoint_swapped_midpoint"]
                              for r in records]) / SHOTS
    angles = np.unwrap(np.angle(2 * probabilities[:, 0] - 1 +
                                1j * (probabilities[:, 2] - probabilities[:, 1])))
    elapsed = TICK * np.array([r["observer_hands"][0]["read_elapsed_pulses"] for r in records])
    angle_radius = 2 * np.arcsin(2 * np.sqrt(2) * BOUND)
    np.testing.assert_allclose(angles - angles[0], elapsed, atol=angle_radius, rtol=0)
    stop = pulses.index(3)
    rate = (angles[stop] - angles[0]) / elapsed[stop]
    rate_radius = angle_radius / elapsed[stop]

    energy = chamber_energy(rng, BOUND)
    assert [energy[m]["observed_energy_relative_to_evacuated_rail"] for m in ("even", "odd")] == [8, 9]
    return {"route": custody, "maintained_code": "lower", "one_active_native_seam": [0, 1],
            "trials_in_each_control_arm": SHOTS, "independent_energy_bank": energy,
            "rate_from_position_clicks_and_observer_clock": rate,
            "rate_99pct_interval_given_clock_menu": [rate - rate_radius, rate + rate_radius],
            "records": records}


def run(ldc, material, cache):
    identity_path = CANDIDATE / "identity.json"
    identity = json.loads(identity_path.read_text())
    assert identity["original_source_partner_receiver"] == [SOURCE, PARTNER, RECEIVER]
    if material:
        named, _, inputs = read_preparations(cache or material, material)
        assert named == (SOURCE, PARTNER, RECEIVER)
        assert inputs == identity["inputs_sha256"]
    release, case, geometry, internal, custody, digests = load_receipts(ldc)
    assert release["fixture"] == FOOTPRINT
    assert release["source"][0] == SOURCE and release["partner"][0] == PARTNER
    assert release["pulse_and_pointer"] == [RECEIVER, 1]
    rng = np.random.default_rng(2026120384)
    return {"fixture": FOOTPRINT, "identity_receipt_sha256": sha256(identity_path.read_bytes()).hexdigest(),
            "collider_input_digests": digests, "source_and_original_partner": [SOURCE, PARTNER],
            "lower_receipt_at": release["pulse_and_pointer"],
            "original_arrival_yes": release["readings"]["same_stock_arrival_then_mode"]["arrival_yes"],
            "original_birth_trials": release["trials_per_arm"],
            "open_guide_position_comparison": open_guide(case, geometry, 1, rng),
            "one_seam_after_tagged_delivery": isolated_chamber(custody, internal, release, rng)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, required=True, help="Original archived collider checkout used by the clock assay")
    parser.add_argument("--material", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert args.material or not args.write
    result = json.dumps(run(args.ldc.resolve(), args.material, args.cache), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text() == result, "Stored candidate readout differs"
    print("Verified position interference on the LDC receiver-tagged lower stock.")
