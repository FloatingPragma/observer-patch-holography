"""Test a common straight rod with authenticated native contact records."""

import argparse
from collections import deque
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS, federation
from model.experiments.mamenas_visser_formation import dynamic_slice, reader
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive
from model.experiments.mamenas_visser_formation.sphere_slice import neighborhood

from ...row_21.radar_frames.rail import BANK, decode_rails
from ..boundary_arrival import transfer


HERE = Path(__file__).resolve().parent
STARTS = 1024
STATION_SEEDS = (20261130041, 20261130057)
QUARTETS = {
    0: ((2, 0), (3, 2), (11, 2)),
    1: ((2, 1), (4, 0), (5, 2)),
    2: ((2, 3), (16, 0), (17, 3)),
    13: ((30336, 0), (30337, 3), (31810, 3)),
    202: ((-333, 2), (-322, 3), (-5, 0)),
}
RADIUS = 18


def graph(owners, gateways):
    neighbors = {(owner, port): [] for owner in owners for port in range(12)}
    for owner in owners:
        for first, second in CELL_SEAMS:
            neighbors[owner, first].append((owner, second))
            neighbors[owner, second].append((owner, first))
    for first, second in gateways:
        neighbors[first].append(second)
        neighbors[second].append(first)
    return neighbors


def level13(folder):
    config = dynamic_slice.read_protocol(folder / "protocol.json")
    home = 31808
    owners = neighborhood(config, 13, home, RADIUS)
    ports = {owner: reader.row(folder, 13, owner, "gates", 3) for owner in owners}
    gateways = []
    for owner, word in ports.items():
        for slot, gate in enumerate(word):
            other, reciprocal = reader.peer(config, 13, owner, slot)
            if owner < other and other in owners:
                facing = ports[other][reciprocal]
                assert reader.peer(config, 13, other, reciprocal) == (owner, slot)
                assert gate & 15 == facing >> 4 and gate >> 4 == facing & 15
                gateways.append(((owner, gate & 15), (other, gate >> 4)))
    return graph(owners, gateways), {
        "local_gateway_bytes_sha256": sha256(
            b"".join(ports[owner] for owner in sorted(ports))
        ).hexdigest()
    }


def level202(pilot_path, topology_path, long_path):
    topology = Topology.load(topology_path)
    owners = topology.owners
    nearby = set(np.flatnonzero(topology.distance <= RADIUS))
    gateways = []
    for row in sorted(nearby):
        for slot, other in enumerate(topology.neighbors[row]):
            if row < other and other in nearby:
                back = topology.reverse_slots[row, slot]
                gateways.append(
                    (
                        (owners[row], int(topology.ports[row, slot])),
                        (owners[other], int(topology.ports[other, back])),
                    )
                )
    native = graph([owners[row] for row in sorted(nearby)], gateways)
    long = json.loads(long_path.read_text())
    home = int(topology.meta["center"])
    assert int(long["run"]["center"]) == home and long["run"]["sweeps"] == 1000
    [long_home] = [entry for entry in long["owners"] if int(entry["owner"]) == home]
    with pilot_path.open("rb") as stream:
        pilot = RecordArchive(stream)
        assert pilot.metadata["topology_digest"] == topology.digest()
        assert pilot.metadata["draw_scheme"] == long["run"]["draw_scheme"]
        pilot_home = pilot.owner_record(home, range(1, pilot.sweeps + 1))
    overlap = len(pilot_home["history"])
    assert len(long_home["history"]) == 1000
    assert pilot_home["sector_word"] == long_home["sector_word"]
    assert pilot_home["history"] == long_home["history"][:overlap]
    return (
        native,
        home,
        {
            "pilot_topology_digest": topology.digest(),
            "long_topology_digest": long["run"]["topology_digest"],
            "long_center_record_sha256": sha256(long_path.read_bytes()).hexdigest(),
            "matching_center_sweeps": overlap,
        },
    )


def shortest_routes(neighbors, origin):
    parents = {origin: None}
    queue = deque([origin])
    while queue:
        site = queue.popleft()
        for target in sorted(neighbors[site]):
            if target not in parents:
                parents[target] = site
                queue.append(target)
    return parents


def path_to(origin, terminal, parents):
    path = [terminal]
    while path[-1] != origin:
        path.append(parents[path[-1]])
    return path[::-1]


def echo(path, neighbors, rng, *, cut=False):
    """The observer uses decoded signs, an independent key and its own ticks."""
    challenge = rng.integers(0, 2, STARTS, dtype=np.int8)
    remote_key = rng.integers(0, 2, STARTS, dtype=np.int8)
    public = challenge.copy()
    waiting = np.ones(STARTS, dtype=bool)
    offers = 0
    tour = path + path[-2::-1]
    trace = []
    for first, second in zip(tour[:-1], tour[1:], strict=True):
        if second not in neighbors[first]:
            raise ValueError("A pulse appointment crossed a non-native link")
        offers += 1
        accepted = np.flatnonzero(waiting)
        negative = rng.binomial(BANK, 0 if cut else 0.5, accepted.size)
        bits = public[accepted]
        decoded = decode_rails(
            np.where(bits == 0, negative, 0), np.where(bits == 1, negative, 0)
        )
        waiting[accepted] = decoded >= 0
        public[accepted] = decoded
        if offers == len(path) - 1:
            public[waiting] ^= remote_key[waiting]
        trace.append(np.bincount(negative, minlength=BANK + 1).tolist())
    reading = (public ^ challenge)[waiting]
    correct = int(np.count_nonzero(reading == remote_key[waiting]))
    wrong = int(waiting.sum()) - correct
    return {
        "roundtrip_ticks": offers if correct else None,
        "correct": correct,
        "wrong": wrong,
        "erasures": STARTS - correct - wrong,
        "negative_count_histograms": trace,
    }


def quartet(neighbors, sites, label, *, cut=False):
    pairs = tuple(combinations(range(4), 2))
    trees = [shortest_routes(neighbors, site) for site in sites]
    paths = {
        f"{i}{j}": path_to(sites[i], sites[j], trees[i])
        for a, b in pairs
        for i, j in ((a, b), (b, a))
    }
    if max(len(paths[f"0{j}"]) - 1 for j in range(1, 4)) > RADIUS // 2:
        raise ValueError("The targets exceed the certified local path bound")
    draws = []
    for seed in STATION_SEEDS:
        rng = np.random.default_rng([seed, label, int(cut)])
        captures = {}
        for i, j in pairs:
            for start, end in ((i, j), (j, i)):
                key = f"{start}{end}"
                capture = echo(paths[key], neighbors, rng, cut=cut)
                assert capture["wrong"] == 0
                assert (capture["correct"] == 0) == cut
                captures[key] = capture
        draws.append(captures)
    result = {"sites": sites, "outbound_paths": paths, "stations": draws}
    if cut:
        return result
    distances = [draws[0][f"{i}{j}"]["roundtrip_ticks"] // 2 for i, j in pairs]
    for captures in draws:
        for (i, j), distance in zip(pairs, distances, strict=True):
            assert captures[f"{i}{j}"]["roundtrip_ticks"] == 2 * distance
            assert captures[f"{j}{i}"]["roundtrip_ticks"] == 2 * distance
    products = sorted(
        [a * b for a, b in zip(distances[:3], distances[:2:-1], strict=True)]
    )
    low, medium, high = products
    mismatch = max(1, sqrt(high / (low + medium)))
    result.update(
        half_return_ticks=distances,
        sorted_pair_products=products,
        ptolemy_excess=high - low - medium,
        minimum_uniform_relative_distance_error=(mismatch - 1) / (mismatch + 1),
    )
    return result


def fresh_work(board):
    """Use the same original 320-owner charge, exposure, source order and rotor."""
    reference = 2496
    source = transfer.SOURCE
    targets = [12 * owner + port for owner, port in QUARTETS[2][:2]]
    age = transfer.AGES[board.cells]
    menu = transfer.schedule(board)
    early, late, escape = transfer.boundary(board, reference, age, len(menu))
    occupancy, _ = transfer.occupation(board, [source, reference], age, menu)
    factor = age / (2 * len(menu))
    original = HERE.parent / "single_source_axes/records.json"
    prior = json.loads(original.read_text())
    stock = transfer.charge.sources()[0]["marked"]
    marked, host = (
        float(np.mean([transfer.charge.mark(s) for s in stock[name]]))
        for name in ("word", "host")
    )
    records = []
    for seed, calibration in zip(STATION_SEEDS, prior["stations"], strict=True):
        race, rotor = (
            np.random.default_rng(child)
            for child in np.random.SeedSequence([seed, 320]).spawn(2)
        )
        escaped = transfer.binomial_band(
            int(race.binomial(transfer.RACE_SHOTS, escape)), transfer.RACE_SHOTS
        )
        forecasts = []
        for port in targets:
            arrivals = race.binomial(transfer.RACE_SHOTS, [early[port], late[port]])
            a, b = (
                transfer.binomial_band(int(x), transfer.RACE_SHOTS) for x in arrivals
            )
            prediction = transfer.charge.times(
                transfer.charge.product(
                    calibration["source_charge"]["in_unit"],
                    transfer.charge.ratio(transfer.charge.minus(a, b), escaped),
                ),
                1 / (2 * len(menu)),
            )
            forecasts.append((port, arrivals, prediction))
        observations = []
        for port, arrivals, prediction in forecasts:
            forward, reverse = [
                transfer.work(
                    float(marked * occupancy[port, i] + host * occupancy[port, j]),
                    rotor,
                )
                for i, j in ((0, 1), (1, 0))
            ]
            work = transfer.charge.times(
                transfer.charge.ratio(
                    transfer.charge.minus(forward[0], reverse[0]),
                    calibration["positive_unit"]["raw"]["work_odd"],
                ),
                factor,
            )
            assert min(prediction[2], work[2]) >= max(prediction[1], work[1])
            observations.append(
                {
                    "port": port,
                    "arrivals": arrivals.tolist(),
                    "prediction": prediction,
                    "work": work,
                    "rotor_banks": [forward[1], reverse[1]],
                }
            )
        records.append(observations)
    return {
        "reference": reference,
        "appointments": age,
        "calibration_sha256": sha256(original.read_bytes()).hexdigest(),
        "stations": records,
    }


def run(usb, pilot, topology, long_center):
    cohorts = {}
    for level in range(3):
        board = federation(level)
        native = {
            divmod(i, 12): [divmod(j, 12) for j in ns]
            for i, ns in enumerate(board.neighbours)
        }
        cohorts[level] = quartet(native, ((0, 0), *QUARTETS[level]), level)
    old, old_provenance = level13(usb)
    cohorts[13] = quartet(old, ((31808, 0), *QUARTETS[13]), 13)
    new, home, new_provenance = level202(pilot, topology, long_center)
    held = ((home, 0), *((home + offset, port) for offset, port in QUARTETS[202]))
    cohorts[202] = quartet(new, held, 202)
    assert all(acquisition["ptolemy_excess"] > 0 for acquisition in cohorts.values())
    cut = quartet(new, held, 202, cut=True)

    # A supplied equal-length contact network exercises a successful chord decoder.
    sites = tuple(range(4))
    paths = {site: [] for site in sites}
    for middle, (left, right) in enumerate(combinations(sites, 2), 4):
        paths[left].append(middle)
        paths[right].append(middle)
        paths[middle] = [left, right]
    euclidean = quartet(paths, sites, 1001)
    assert euclidean["half_return_ticks"] == [2] * 6 and euclidean["ptolemy_excess"] < 0
    return {
        "launches_per_directed_bank": STARTS,
        "seeds": STATION_SEEDS,
        "cohorts": cohorts,
        "level13_input": old_provenance,
        "level202_input": new_provenance,
        "held_coupling": cut,
        "supplied_equilateral_chord_control": euclidean,
        "original_source_work": fresh_work(federation(2)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("usb", type=Path)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("long_center", type=Path)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    records = run(options.usb, options.pilot, options.topology, options.long_center)
    output = json.dumps(records, separators=(",", ":"), allow_nan=False) + "\n"
    receipt = HERE / "records.json"
    if options.write:
        receipt.write_text(output)
    elif output != receipt.read_text():
        raise ValueError("Stored direct-rod comparison differs")
    print("Verified two-way ruler cohorts, controls and original charge work.")
