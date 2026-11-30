"""Compare full native sign tapes and terminal phases on two archived lanes."""

import argparse
import gzip
from hashlib import sha256
from itertools import pairwise, permutations
import json
from math import sqrt
from pathlib import Path

import numpy as np

from ..charged_gateway_phase import measure as gateway
from ..charged_phase_transfer import measure as phase
from ..gateway_exit_fringe import measure as exit_fringe
from ..gateway_native_parity import measure as range_link
from ..gateway_optical import source
from . import transport

HERE = Path(__file__).resolve().parent
SHOTS = 2**26
FAMILY = 2**25
SEEDS = (226421, 226433)
PREPARATIONS = {"X+": (1, 1), "X-": (1, -1), "Y+": (1, 1j), "Y-": (1, -1j),
                "Z+": (1, 0), "Z-": (0, 1)}
TOL = 2e-12


def chosen_paths(peer, starts):
    word = gateway.recoil.sphere.clock.rest.sphere.first_word(peer)
    clear = [index for index, sector in enumerate(word) if sector == 0 and index not in starts]
    seams = {frozenset(edge) for edge in gateway.recoil.law.LABELLING}
    choices = (((starts[0], a, b), (starts[1], c, d)) for a, b, c, d in permutations(clear, 4))
    return min(paths for paths in choices if all(
        frozenset(edge) in seams for path in paths for edge in pairwise(path)
    ))


def prepare(rails, clear):
    original = rails @ clear.conj()
    np.testing.assert_allclose(rails, original[..., None]*clear, atol=TOL, rtol=0)
    held = np.moveaxis(original, 1, 2)
    incoming = held[:, 0] + 1j*held[:, 1]
    np.testing.assert_allclose((abs(incoming)**2).sum(axis=1), (abs(held)**2).sum(axis=(1, 2)), atol=TOL, rtol=0)
    packets = {label: incoming[:, None] * np.asarray(amps)[None, :, None] / sqrt(sum(abs(v)**2 for v in amps))
               for label, amps in PREPARATIONS.items()}
    return {**packets, "held": held}


def earlier_stop(events, weights):
    """Trace over the complete instrument after its recorded first success."""
    labels, law = [], []
    for event, row in zip(events, weights, strict=True):
        if event.startswith("first_stay"):
            tape = event.split(":")[1]
            continuation = [value for late, value in zip(events, weights, strict=True)
                            if late.startswith("second_") and late.split(":")[1] == tape]
            labels.extend((event, "first_move:" + tape))
            law.extend((row, np.sum(continuation, axis=0)))
    return tuple(labels), np.array(law)


def counter_law(packets, misses, events, weights, detector, moved, copied=False):
    """Apply joint lane quadratures to normalized orthogonal branch isometries."""
    density = (abs(packets)**2).sum(axis=2)
    common = np.sum(packets[:, 0].conj()*packets[:, 1], axis=1)
    branches = density[:, None, :] * weights[None, :, :]
    table = np.zeros((len(misses), len(events)+1, 5))
    table[:, 0, 0] = misses
    for i, event in enumerate(events, 1):
        left, right = branches[:, i-1].T
        if not event.startswith(moved):
            table[:, i, 0] = left + right
        elif detector == "Z":
            table[:, i, 1], table[:, i, 2] = left, right
        elif copied:
            table[:, i, 1:3] = left[:, None]/2
            table[:, i, 3:5] = right[:, None]/2
        else:
            value = (common.real if detector == "X" else common.imag) * sqrt(np.prod(weights[i-1]))
            table[:, i, 1] = (left + right)/2 + value
            table[:, i, 2] = (left + right)/2 - value
    np.testing.assert_allclose(table.sum(), 1, atol=TOL, rtol=0)
    return table


def bank(rng, packets, misses, events, weights, detector, moved, copied=False):
    law = counter_law(packets, misses, events, weights, detector, moved, copied)
    return phase.bank(rng, law, SHOTS).tolist()


def read_launch(rng, prepared, misses, one, two, plain_one):
    stops = {"input": (("used",), np.ones((1, 2)), "used"),
             "one": (*one, "first_move"), "two": (*two, "second_move")}
    settings = {
        label: {stop: {detector: bank(rng, rays, misses, events, weights, detector, moved)
                       for detector in "XYZ"}
                for stop, (events, weights, moved) in stops.items()}
        for label, rays in prepared.items()
    }
    copied = {detector: bank(rng, prepared["Y+"], misses, *two, detector, "second_move", copied=True)
              for detector in "XY"}
    plain = {label: bank(rng, prepared[label], misses, *plain_one, "Z", "first_move") for label in ("Z+", "Z-")}
    return {"settings": settings, "copied": copied, "unoriented": plain}


def references(rng, ideal):
    records = []
    for row in ideal:
        copy = {key: row[key] for key in ("stage", "lane", "prior_sign")}
        for setting in ("before", "after"):
            plus = rng.binomial(SHOTS, (1+np.array(row[setting]))/2)
            copy[setting] = np.column_stack((plus, SHOTS-plus)).tolist()
        records.append(copy)
    return records


def run():
    sources = source.open_sources()
    donors = sources.pop("donors")
    route_file = gateway.HERE / "gateway_sources.json.gz"
    exit_file = exit_fringe.HERE / "records.json.gz"
    optical = gzip.decompress((HERE.parent / "gateway_optical" / "records.json.gz").read_bytes())
    optical_rows = json.loads(optical)["donors"]
    routes = {tuple(row["source"]): row for row in json.loads(gzip.decompress(route_file.read_bytes()))["routes"]}
    exits = {tuple(row["source"]): row for row in json.loads(gzip.decompress(exit_file.read_bytes()))["donors"]}
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    packets = []
    for donor, optical_row in zip(donors, optical_rows, strict=True):
        key = donor["source"]
        assert list(key) == optical_row["source"]
        route = routes[key]
        entrance = route["gates"][route["selected_slot"]]["peer_port"]
        exit_port = exits[key]["exit_port"]
        peer = route["peer_excerpt"]
        paths = chosen_paths(peer, (entrance, exit_port))
        exit_clear = gateway.material(peer, exit_port, 0)
        hosts = tuple((exit_clear, *(gateway.material(peer, port, 0) for port in path[1:])) for path in paths)
        events, weights, ideal = transport.instrument(paths, hosts)
        plain_events, plain_weights, _ = transport.instrument(paths, hosts, oriented=False)
        one, two = earlier_stop(events, weights), (events, weights)
        plain_one = earlier_stop(plain_events, plain_weights)
        assert one[0] == plain_one[0]
        for event, value in zip(events, weights, strict=True):
            expected = 1/8 if event.startswith("first_stay") else 1/64
            np.testing.assert_allclose(value, expected, atol=TOL, rtol=0)
        prepared = [prepare(rails, exit_clear) for rails in donor["launches"]]
        stations = []
        for rng in rngs:
            stations.append({
                "references": references(rng, ideal),
                "ranging": [range_link.rod(rng, edge) for path in paths for edge in pairwise(path)],
                "launches": [read_launch(rng, prep, misses, one, two, plain_one)
                             for prep, misses in zip(prepared, donor["misses"], strict=True)],
            })
        packets.append({"source": key, "paths": paths, "history": donor["history"],
                        "events": {"one": ("miss", *one[0]), "two": ("miss", *events)}, "stations": stations})
    return {**sources, "optical_sha256": sha256(optical).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "shots": SHOTS, "family": FAMILY, "seeds": SEEDS, "donors": packets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="save the deterministic native-band receipt")
    args = parser.parse_args()
    raw = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "native-band counts differ from replay"
    print(f"2 physical lane pairs, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
