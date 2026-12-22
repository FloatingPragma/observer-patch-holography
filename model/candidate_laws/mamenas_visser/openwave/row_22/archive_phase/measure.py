"""Read a marked launch, its retained arrival and both directions of one route."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology
from model.experiments.mamenas_visser_formation.reference import X, Y

from ...observer_atlas.smart_batch.records import counts, digest
from ..closed_route import measure as closed
from ..marked_route_phase import measure as marked
from ..marked_route_phase import verify as decoder
from ..source_orientation.measure import receiver
from ..transported_phase import archive
from ..transported_phase import measure as transport

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
RUN = HERE.parents[1] / "row_11/large_slice/aws_1000_sweep_run.json"
STOPS = (1, 48, 100, 500, 1000)
SEEDS = (302381, 302389)
HERALD_PLANE = (0, 1)
SOURCE_SHOTS = 2**27


def center_excerpt(path, topology):
    data = json.loads(path.read_bytes())
    (owner,) = data["owners"]
    history = owner["history"]
    top = Topology.load(topology)
    center = int(top.distance.argmin())
    owners = top.owners
    assert int(owner["owner"]) == owners[center] == int(data["run"]["center"])
    assert [entry["sweep"] for entry in history] == list(range(1, 1001))
    links = []
    for slot, port in enumerate(top.ports[center]):
        neighbor = top.neighbors[center, slot]
        facing = int(top.ports[neighbor, top.reverse_slots[center, slot]])
        endpoints = (int(port), facing)
        pair = endpoints if owners[center] < owners[neighbor] else endpoints[::-1]
        links.append([int(port), list(pair)])
    return {
        "archive_file_sha256": digest(path),
        "topology_source_digest": top.digest(),
        "run": data["run"],
        "owner": owner["owner"],
        "sector_word": owner["sector_word"],
        "links": links,
        "banks_hex": np.array([entry["sign_banks"] for entry in history], dtype="u1")
        .tobytes()
        .hex(),
        "clicks_hex": np.array(
            [[entry["click_word_A"], entry["click_word_B"]] for entry in history],
            dtype="<u2",
        )
        .tobytes()
        .hex(),
    }


def replay_center(excerpt):
    archive_run = json.loads(RUN.read_bytes())
    verified = archive_run["archive"]["independent_client_verification"]
    owner = int(excerpt["owner"])
    run = excerpt["run"]
    for key in (
        "level",
        "arm",
        "sweeps",
        "center",
        "topology_digest",
        "records_sha256",
    ):
        assert run[key] == archive_run["summary"][key]
    assert owner == int(run["center"])
    assert excerpt["sector_word"] == int(sim.source_words(202, (owner,), "native")[0])
    banks = bytes.fromhex(excerpt["banks_hex"])
    clicks = bytes.fromhex(excerpt["clicks_hex"])
    assert sha256(banks).hexdigest() == verified["center_bank_sha256"]
    assert sha256(clicks).hexdigest() == verified["center_click_sha256"]
    banks = np.frombuffer(banks, dtype="u1").reshape(1000, 33)
    clicks = np.frombuffer(clicks, dtype="<u2").reshape(1000, 2)
    sectors = (excerpt["sector_word"] >> np.arange(12)) & 1
    stocks = np.where(sectors[:, None], Y, X).astype(complex)
    posts = [(pair, pair) for pair in transport.LAW.LABELLING]
    posts += [(pair, (port,)) for port, pair in excerpt["links"]]
    draw = sim.wide_draws(202)
    held = {}
    for index, masks in enumerate(banks):
        internal = range(30) if index % 2 == 0 else range(29, -1, -1)
        for seam in (*internal, 30, 31, 32):
            pair, ports = posts[seam]
            pulse = sim.rotation(*pair, int(masks[seam]).bit_count())
            np.testing.assert_array_equal(pulse.imag, 0)
            stocks[list(ports)] = stocks[list(ports)] @ pulse.T
        probabilities = 1 - np.abs(stocks[np.arange(12), 3 * sectors]) ** 2
        raw = draw(index, sim.READER, 0, (owner,), 24).reshape(2, 12)
        np.testing.assert_array_equal(
            (raw < probabilities) @ (1 << np.arange(12)), clicks[index]
        )
        if index + 1 in STOPS:
            held[index + 1] = [
                np.outer(
                    stock[3 * sector : 3 * (sector + 1)],
                    stock[3 * sector : 3 * (sector + 1)].conj(),
                )
                for stock, sector in zip(stocks, sectors, strict=True)
            ]
    return sectors, held


def cohorts(excerpt, inputs):
    for item in inputs["samples"]:
        source, received = item["source"], item["receiver"]
        a, b = item["gateway_ports"]
        name = f"L13/{source['cell']}:{a}/{received['cell']}:{b}"
        pair = (a, b) if source["cell"] < received["cell"] else (b, a)
        _, _, face, hosts = closed.source_sites(inputs, name, pair, None, False)
        stock = archive.stock(source, a, 1)
        clear = archive.stock(received, b, 0)
        yield name, stock, clear, pair, b, face, hosts

    sectors, held = replay_center(excerpt)
    (donor,) = np.flatnonzero(sectors)
    target = min(closed.BOARDS.neighbours[donor])
    face = next(
        face for face in closed.BOARDS.faces() if target in face and donor not in face
    )
    for sweep, stocks in held.items():
        hosts = {p: stock for p, stock in enumerate(stocks) if not sectors[p]}
        yield (
            f"L202/{excerpt['owner']}/sweep-{sweep}",
            stocks[donor],
            hosts[target],
            tuple(sorted((int(donor), target))),
            target,
            face,
            hosts,
        )


def probabilities(stock, plane):
    basis = receiver(*plane)[1]["circular"]
    return np.diag(basis.conj() @ stock @ basis.T).real


def herald(stock):
    projectors, _ = receiver(*HERALD_PLANE)
    weights = probabilities(stock, HERALD_PLANE)
    np.testing.assert_allclose(weights[0], weights[1], atol=2e-13, rtol=0)
    assert min(weights[:2]) > 0
    plus, minus = (
        projectors[label] @ stock @ projectors[label] for label in ("plus", "minus")
    )
    return weights, {
        "native": stock,
        "plus": plus / weights[0],
        "minus": minus / weights[1],
        "mixed": (plus + minus) / (weights[0] + weights[1]),
    }


def acquire(excerpt, inputs):
    samples = tuple(cohorts(excerpt, inputs))
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        cases = {}
        for name, source, clear, edge, root, face, stock in samples:
            weights, sources = herald(source)
            data = {
                "face": face,
                "first_contact": edge,
                "herald": counts(rng, weights, SOURCE_SHOTS).tolist(),
                "launch": {
                    arm: {
                        f"{i}{j}": counts(
                            rng, probabilities(material, (i, j)), SOURCE_SHOTS
                        ).tolist()
                        for i, j in marked.PLANES
                    }
                    for arm, material in sources.items()
                },
            }
            cases[name] = data
            gates = {
                arm: transport.gateway(material, clear, edge, 0, "retained")
                for arm, material in sources.items()
            }
            for gate in gates.values():
                np.testing.assert_allclose(
                    gate.trace(axis1=2, axis2=3),
                    gates["native"].trace(axis1=2, axis2=3),
                    atol=2e-13,
                    rtol=0,
                )
            arrivals = {arm: marked.received(gate) for arm, gate in gates.items()}
            data["arrivals"] = {
                arm: {
                    f"{i}{j}": marked.arrival_bank(
                        rng,
                        gate,
                        np.ones(1),
                        False,
                        receiver(i, j)[1]["circular"],
                        arrivals[arm],
                    )
                    for i, j in marked.PLANES
                }
                for arm, gate in gates.items()
            }
            if face is not None:
                ports = (root, *sorted(set(face) - {root}))
                hosts = [stock[p] for p in ports[1:]]
                for host in hosts:
                    np.testing.assert_array_equal(host.imag, 0)
                data["words"] = [
                    marked.compare_word(
                        rng, ports, hosts, gates, arrivals, np.ones(1), False, word
                    )
                    for word in product((1, -1), repeat=3)
                ]
        stations.append({"seed": seed, "cases": cases})
    return {
        "schema": "oph.mamenas-visser.ow22.archive-phase.v1",
        "source_sha256": {
            "instrument": digest(Path(__file__)),
            "formation_law": digest(Path(transport.LAW.__file__)),
            "native_sweep": digest(Path(sim.__file__)),
            "retained_gateway": digest(Path(transport.__file__)),
            "marked_route": digest(Path(marked.__file__)),
            "decoder": digest(Path(decoder.__file__)),
            "level_13_accession": digest(transport.EXCERPT),
            "level_202_run": digest(RUN),
        },
        "center_excerpt": excerpt,
        "shots": marked.SHOTS,
        "calibration_shots": marked.CALIBRATION_SHOTS,
        "source_shots": SOURCE_SHOTS,
        "herald_plane": HERALD_PLANE,
        "stations": stations,
    }


def summarize(data):
    """Reduce counts using separately read arrival, host and coefficient banks."""
    by_level = {
        level: {
            "cases": 0,
            "eligible_routes": 0,
            "resolved": 0,
            "resolved_power_tests": 0,
            "native_launch_upper": 0.0,
            "native_arrival_upper": 0.0,
            "native_route_upper": 0.0,
            "herald_rate_min": 1.0,
            "herald_rate_max": 0.0,
            "strongest_heralded_y_lower": 0.0,
            "minimum_cubed_separation": 1.0,
        }
        for level in ("L13", "L202")
    }
    for station in data["stations"]:
        for name, row in station["cases"].items():
            reduced = by_level[name.split("/", 1)[0]]
            reduced["cases"] += 1
            measured = decoder.signed(row["herald"], 2e-13)
            decoder.intersects(decoder.bounds(measured), (0.0, 0.0))
            admitted = sum(row["herald"][:2]) / SOURCE_SHOTS
            reduced["herald_rate_min"] = min(reduced["herald_rate_min"], admitted)
            reduced["herald_rate_max"] = max(reduced["herald_rate_max"], admitted)
            for arm, planes in row["launch"].items():
                for plane, bank in planes.items():
                    assert sum(bank) == SOURCE_SHOTS
                    observed = decoder.signed(bank, 2e-13)
                    expected = (
                        {"plus": 1.0, "minus": -1.0}.get(arm, 0.0)
                        if plane == "01"
                        else 0.0
                    )
                    decoder.intersects(decoder.bounds(observed), (expected, expected))
                    if arm == "native":
                        bound = abs(observed["mean"]) + observed["radius"]
                        reduced["native_launch_upper"] = max(
                            reduced["native_launch_upper"], bound
                        )
            arrivals = {
                arm: {
                    plane: decoder.decode_bank(bank, data["shots"], False)
                    for plane, bank in planes.items()
                }
                for arm, planes in row["arrivals"].items()
            }
            for plane in decoder.PLANES:
                for sign in decoder.GATEWAY_SIGNS:
                    controls = {
                        arm: decoder.bounds(arrivals[arm][plane][sign])
                        for arm in arrivals
                    }
                    decoder.intersects(controls["native"], (0.0, 0.0))
                    decoder.intersects(controls["mixed"], (0.0, 0.0))
                    decoder.intersects(
                        controls["plus"], decoder.negate(controls["minus"])
                    )
                    reduced["native_arrival_upper"] = max(
                        reduced["native_arrival_upper"], *map(abs, controls["native"])
                    )
            if row["face"] is None:
                continue
            reduced["eligible_routes"] += 1
            for raw in row["words"]:
                details = decoder.read_word(
                    raw,
                    arrivals,
                    data["shots"],
                    data["calibration_shots"],
                    False,
                    False,
                )
                for outcomes in details["gateway_signs"].values():
                    for arm in ("plus", "minus"):
                        if (value := outcomes[arm]["resolved_y_lower"]) > 0:
                            reduced["resolved"] += 1
                            reduced["strongest_heralded_y_lower"] = max(
                                reduced["strongest_heralded_y_lower"], value
                            )
                            reduced["resolved_power_tests"] += 1
                            reduced["minimum_cubed_separation"] = min(
                                reduced["minimum_cubed_separation"],
                                outcomes[arm]["cubed_departure_lower"],
                            )
                    for q in decoder.QUADRATURES:
                        reduced["native_route_upper"] = max(
                            reduced["native_route_upper"],
                            *map(abs, decoder.bounds(outcomes["native"][q])),
                        )
    return by_level


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--center", type=Path)
    parser.add_argument("--topology", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if (args.center is None) != (args.topology is None):
        parser.error("Supply both the center export and its pilot topology")
    inputs = json.loads(transport.EXCERPT.read_bytes())
    if args.archive is not None:
        assert archive.extract(args.archive) == inputs
    expected = gzip.decompress(RECEIPT.read_bytes()) if RECEIPT.exists() else None
    if args.center is None and expected is None:
        parser.error(
            "Supply the center export and its pilot topology to create the receipt"
        )
    excerpt = (
        center_excerpt(args.center, args.topology)
        if args.center is not None
        else json.loads(expected)["center_excerpt"]
    )
    result = acquire(excerpt, inputs)
    result["summary"] = summarize(result)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif payload != expected:
        raise SystemExit("Archived phase count receipt differs")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
