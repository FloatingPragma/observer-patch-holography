"""Replay the spatial and weak clock comparisons on a certified Level 202 birth."""

import argparse
import json
from math import atan2, log, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ....spacetime.rank_attachment import PORT_SHA
from ...row_01.fragmentation.measure import hash_file
from ..local_clock_fringe.attachments import archive
from ..local_clock_fringe.carried_hand import TICK, station_bank
from ..local_clock_fringe.running_attachment import OUT as RUNNING
from ..release_clock import HERE, birth_density, extract_large_contacts, large_cuts
from .measure import EFFECTS, READS, evolve, generator, local_density, phase_stats, simulate
from .separation import single_frequency_obstruction

OUT = Path(__file__).with_name("level202-readout.json")
PULSES = (0, 1, 3, 6, 9, 12, 18, 24)
SHOTS = 1 << 18
RADIUS = sqrt(2 * log(2 * 160 / .01) / SHOTS)


def native_geometry(material, ports):
    contacts = json.dumps(extract_large_contacts(material), indent=2) + "\n"
    assert contacts == (HERE / "level202-contacts.json").read_text()
    ends, _, loads, _ = large_cuts()
    evidence = archive(material, *ends)
    assert hash_file(ports) == PORT_SHA
    keys = np.memmap(material / "keys.u64", mode="r", dtype="<u8")
    port_rows = np.memmap(ports, mode="r", dtype="u1", shape=(len(keys), 3))
    mouths = []
    for owner, other in zip(ends, ends[::-1]):
        row = evidence["compared_rows"][str(owner)]
        slot = row["peers"].index(other)
        assert row["enrollment"] >> slot & 1
        index = int(keys.searchsorted(np.uint64(owner)))
        assert int(keys[index]) == owner
        mouths.append(int(port_rows[index, slot]))
    assert set(loads) == {0, 2}
    return {"owners": ends, "gateway_ports_in_each_owner": mouths, "ports_sha256": PORT_SHA,
            "material_digests": evidence["table_digests"]}


def connected_cells(geometry, loads, rng):
    a, b = geometry["gateway_ports_in_each_owner"]
    mouth_pair = (a, 12 + b)
    edges = {tuple(sorted((i + offset, j + offset))) for i, j in CELL_SEAMS for offset in (0, 12)}
    edges.add(mouth_pair)
    words, reverse, h = generator(24, sorted(edges))
    start = [words.index(mouth_pair), words.index(mouth_pair[::-1])]
    vector = np.zeros(len(words))
    vector[start] = [1 / sqrt(2), -1 / sqrt(2)]
    np.testing.assert_allclose(np.outer(vector[start], vector[start]),
                               np.asarray(birth_density(loads), float)[1:3, 1:3], atol=2e-15)
    adjacent = np.array([tuple(sorted(w)) in edges for w in words])
    obstruction = single_frequency_obstruction(h, np.rint(sqrt(2) * vector).astype(int), adjacent)
    states = evolve(h, vector, np.array(PULSES) * TICK)
    np.testing.assert_allclose(states[:, reverse], -states, rtol=0, atol=2e-12)
    clocks = station_bank(rng, {str(i): p for i, p in enumerate(PULSES)}, geometry["owners"])
    rows = []
    for i, state in enumerate(states):
        local = local_density(state, words, mouth_pair)
        p = np.einsum("xyij,ji->xy", EFFECTS, local).real
        p = np.clip(p, 0, 1)
        p[p < 1e-14] = 0
        weak_counts = [rng.multinomial(SHOTS, s / s.sum()).tolist() for s in p]
        exact = phase_stats(p)
        np.testing.assert_allclose(exact, [exact[0], -exact[0], 0, 0], atol=2e-12, rtol=0)
        measured = phase_stats(np.array(weak_counts) / SHOTS)
        np.testing.assert_allclose(measured, exact, atol=RADIUS, rtol=0)
        port_probabilities = np.abs(state) ** 2
        location_counts = rng.multinomial(SHOTS, port_probabilities / port_probabilities.sum())
        adjacency_probability = np.clip(port_probabilities[adjacent].sum(), 0, 1)
        linked = int(location_counts[adjacent].sum())
        assert abs(linked / SHOTS - adjacency_probability) < RADIUS
        rows.append({"station_clock_records": clocks["decoded_records"][str(i)],
                     "joint_port_location_counts": location_counts.tolist(),
                     "separation_counts_linked_unlinked": [linked, SHOTS - linked],
                     "birth_mouth_sign_counts": weak_counts,
                     "exact_adjacent_probability": round(float(adjacency_probability), 12),
                     "exact_both_at_birth_mouths_probability": round(float(exact[0]), 12),
                     "measured_raw_yx": float(measured[2])})
    assert min(row["separation_counts_linked_unlinked"][0] for row in rows) < SHOTS - 4 * RADIUS * SHOTS
    return {"edges": len(edges), "aperture_two_cell_ports_including_shared_birth_seam": 24,
            "pair_readout_settings": READS, "joint_sign_order_each_axis": [-1, 0, 1],
            "location_bin_order_for_upper_and_lower_ports": words,
            "shots_each": SHOTS, "simultaneous_sign_error_bound": RADIUS,
            "exact_single_frequency_obstruction": obstruction, "records": rows}


def run(geometry):
    ends, rank, loads, later = large_cuts()
    assert tuple(geometry["owners"]) == ends
    rng = np.random.default_rng(2026120337)
    isolated = simulate(2, ((0, 1),), (0, 1), loads, rng, .028, 1.)
    first_delay = isolated["records"]["partner_lower"][1]
    shot_count = sum(first_delay["simulated_sign_histograms"][0])
    _, _, y, z = phase_stats(np.array(first_delay["simulated_sign_histograms"]) / shot_count)
    rate = atan2(y, z) / first_delay["exposure"]
    assert abs(rate - 1) < .055
    isolated["counted_launch_read_rate_from_first_positive_delay"] = rate
    native = next(v for v in json.loads((HERE / "release-clock.json").read_text())["profiles"]
                  if v["level"] == 202)
    assert tuple(native["pair_addresses_or_core_offsets"]) == ends
    running = json.loads(RUNNING.read_text())["observer_hand_and_tag_records"]
    return {"scope": "Authenticated Level 202 birth and native quiet cuts. "
                     "Continuous apertures, independent station hands and repeated replicas are instrumentation.",
            "geometry": geometry, "formation_rank": rank, "starting_loads": loads,
            "later_ordinary_contacts": later, "native_readout": native,
            "isolated_birth_seam_comparison": isolated,
            "two_cells_without_launch_read": connected_cells(geometry, loads, rng),
            "commissioned_hand_phase_at_same_booking": {
                name: row["material_phase_modulo_full_turn"] for name, row in running.items()
                if name in {"booked_crossing", "parked_crossing", "station_match"}}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--material", type=Path)
    cli.add_argument("--ports", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    assert bool(args.material) == bool(args.ports)
    assert args.material or not args.write
    geometry = native_geometry(args.material, args.ports) if args.material else json.loads(OUT.read_text())["geometry"]
    result = json.dumps(run(geometry), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(result)
    else:
        assert result == OUT.read_text(), "Level 202 clock receipt differs"
    print("Level 202 spatial, weak and running-hand comparisons verified.")
