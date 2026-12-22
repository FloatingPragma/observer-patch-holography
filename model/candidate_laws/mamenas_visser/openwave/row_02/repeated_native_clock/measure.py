"""Read a repeated native clock with the two logical lanes kept coherent."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..charged_gateway_phase import measure as gateway
from ..gateway_exit_fringe import measure as exit_fringe
from ..gateway_optical import source
from ..parallel_native_band import measure as parallel
from . import cycle

HERE = Path(__file__).resolve().parent
SHOTS = 2**48
FAMILY = 2**22
SEEDS = (226531, 226547)
SIGNS = {"active": "-", "parked": "+"}
MISSES = ("flip_left", "flip_right", "flip_both", "stay")
SETTINGS = {"even": "X+", "odd": "X-", "quarter": "Y+", "held": "held"}
TOL = 2e-12


def sample(rng, values):
    """Keep small return bins at full precision, with the largest bin last."""
    weights = np.asarray(values).flatten().copy()
    assert weights.min() >= -TOL and abs(weights.sum() - 1) <= TOL
    weights = weights.clip(0)
    largest = np.argmax(weights)
    weights[[largest, -1]] = weights[[-1, largest]]
    counts = rng.multinomial(SHOTS, weights)
    counts[[largest, -1]] = counts[[-1, largest]]
    return counts.reshape(np.shape(values)).tolist()


def signed_counts(rng, means):
    p = (1 + np.asarray(means)) / 2
    plus = rng.binomial(SHOTS, p.clip(0, 1))
    return np.stack((plus, SHOTS - plus), axis=-1).tolist()


def tape(stop):
    events, weights = ["miss"], [0.]
    for stage in range(1, 1 + 4*stop):
        events.extend(f"{stage}:{terminal}" for terminal in MISSES)
        reached = 8.**(1-stage)
        weights.extend(reached * factor for factor in (.25, .25, .25, .125))
    events.append("returned")
    weights.append(8.**(-4*stop))
    np.testing.assert_allclose(np.sum(weights), 1., atol=TOL, rtol=0)
    return events, np.array(weights)


def clock_lines(rotation):
    energies, vectors = np.linalg.eig(rotation)
    index = np.argmax(np.angle(energies), axis=1)
    return vectors[np.arange(2), :, index]


def record_tables(packet, rotation, lines):
    """Read fixed-lab orbital clocks and, separately, the transported aperture."""
    moved = np.einsum("lki,hli->hlk", rotation, packet)
    power = np.sum(abs(packet)**2, axis=2)
    mass = np.sum(power, axis=1)
    moments = np.sum(packet.conj()*moved, axis=2)
    first_line = np.einsum("lk,hlk->hl", lines.conj(), packet)
    returned_line = np.einsum("lk,hlk->hl", lines.conj(), moved)
    aperture = np.sum(packet[:, 0].conj()*packet[:, 1], axis=1)
    rows = {}
    for name, weight, value in (
        ("clock", mass, moments.sum(axis=1)),
        ("opposite", mass, moments[:, 0]-moments[:, 1]),
        ("line0", abs(first_line[:, 0])**2, first_line[:, 0].conj()*returned_line[:, 0]),
        ("line1", abs(first_line[:, 1])**2, first_line[:, 1].conj()*returned_line[:, 1]),
        ("rail", mass, 2*aperture),
    ):
        for axis, quadrature in (("x", value.real), ("y", value.imag)):
            rows[f"{name}_{axis}"] = np.column_stack((mass - weight, (weight + quadrature)/2,
                                                       (weight - quadrature)/2))
    rows["rail_z"] = np.column_stack((np.zeros_like(mass), power))
    return rows


def detector_banks(rng, packet, misses, rotation, lines, weights):
    outcome_weight = np.sum(abs(packet)**2, axis=(1, 2))
    tables = np.zeros((len(misses), len(weights), 3))
    tables[:, :, 0] = outcome_weight[:, None]*weights
    tables[:, 0, 0] = misses
    banks = {}
    for label, terminal in record_tables(packet, rotation, lines).items():
        tables[:, -1] = terminal*weights[-1]
        banks[label] = sample(rng, tables)
    return banks


def raw_reverse(rng, packet, misses, calibration):
    mass = np.sum(abs(packet)**2, axis=(1, 2))
    eligible = 8.**-2 * mass
    before = {row["lane"]: row["before"] for row in calibration if row["stage"] == 3}
    np.testing.assert_allclose(list(before.values()), -1., atol=TOL, rtol=0)
    result = {}
    for lane, label in enumerate(("left", "right")):
        probabilities = np.zeros((len(misses), 6))
        probabilities[:, 0] = misses
        probabilities[:, 1] = mass - eligible
        vacant_positive = (1 + before[1-lane]) / 2
        rates = ((vacant_positive, 1-vacant_positive, vacant_positive, 1-vacant_positive)
                 if lane == 0 else (vacant_positive, vacant_positive, 1-vacant_positive, 1-vacant_positive))
        probabilities[:, 2:] = eligible[:, None] * np.array(rates)/2
        result[label] = sample(rng, probabilities)
    return result


def launch(rng, prepared, misses, programs, stops, lines):
    outputs = {
        name: {
            setting: {str(n): detector_banks(rng, prepared[label], misses, turns[n], lines, law)
                      for n, (_, law) in enumerate(stops)}
            for setting, label in SETTINGS.items()
        }
        for name, (turns, _) in programs.items()
    }
    raw = raw_reverse(rng, prepared["held"], misses, programs["active"][1])
    return {"arms": outputs, "raw_reverse": raw}


def calibrations(rng, rows):
    return [{**row, **{setting: signed_counts(rng, row[setting]) for setting in ("before", "after")}}
            for row in rows]


def run():
    sources = source.open_sources()
    donors = sources.pop("donors")
    route_path = gateway.HERE / "gateway_sources.json.gz"
    earlier = gzip.decompress((parallel.HERE / "records.json.gz").read_bytes())
    earlier_rows = json.loads(earlier)["donors"]
    routes = {tuple(d["source"]): d for d in json.loads(gzip.decompress(route_path.read_bytes()))["routes"]}
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    stops = [tape(n) for n in range(3)]
    results = []
    for donor, prior in zip(donors, earlier_rows, strict=True):
        key = donor["source"]
        assert prior["source"] == list(key) and prior["history"] == [list(row) for row in donor["history"]]
        paths = tuple(tuple(path) for path in prior["paths"])
        peer = routes[key]["peer_excerpt"]
        assert parallel.chosen_paths(peer, tuple(path[0] for path in paths)) == paths
        exit_clear = gateway.material(peer, paths[1][0], 0)
        hosts = tuple((exit_clear, *(gateway.material(peer, port, 0) for port in path[1:])) for path in paths)
        programs = {name: cycle.program(paths, hosts, sign) for name, sign in SIGNS.items()}
        lines = clock_lines(programs["active"][0][1])
        modes, _ = exit_fringe.clock_frame(tuple(sorted(path[0] for path in paths)))
        prepared = [{name: np.einsum("ki,hli->hlk", modes, packet)
                     for name, packet in parallel.prepare(rails, exit_clear).items()}
                    for rails in donor["launches"]]
        stations = [{
            "calibrations": {name: calibrations(rng, rows) for name, (_, rows) in programs.items()},
            "rotations": {name: signed_counts(rng, turns[1]) for name, (turns, _) in programs.items()},
            "launches": [launch(rng, states, misses, programs, stops, lines)
                         for states, misses in zip(prepared, donor["misses"], strict=True)],
        } for rng in rngs]
        results.append({"source": key, "paths": paths, "history": donor["history"], "stations": stations,
                        "events": {str(n): labels for n, (labels, _) in enumerate(stops)}})
    return {**sources, "prior_sha256": sha256(earlier).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "shots": SHOTS, "family": FAMILY, "seeds": SEEDS, "donors": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="save the native-clock receipt")
    args = parser.parse_args()
    raw = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "native clock counts differ from replay"
    print(f"2 repeated native clocks, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
