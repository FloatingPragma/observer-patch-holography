"""Measure marked winding, quiet returns and active negative clocks on wide cycles."""

import argparse
from collections import defaultdict, deque
from functools import cache
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import operators

HERE = Path(__file__).resolve().parent
TAPE = HERE.parents[1] / "row_11" / "long_slice" / "wide_trajectory.npz"
LENGTHS = (1, 4, 12, 32)
STOPS = (1, 4, 16, 32)
SHOTS = 2**26
SEEDS = (2026291501, 2026291543)
RADIUS = sqrt(2 * log(2 * 2**18 / 0.01) / SHOTS)
NB = tuple(
    sorted(q if p == v else p for p, q in law.LABELLING if v in (p, q))
    for v in range(12)
)


def dual_face(cfg, owner, slot):
    start = owner, slot
    edges = []
    while True:
        other, back = peer(cfg, 202, owner, slot)
        edges.append(tuple(sorted((owner, other))))
        owner, slot = other, (back + 1) % 3
        if (owner, slot) == start:
            return frozenset(edges)
        if len(edges) > 6:
            raise ValueError("Dual face did not close around one primal vertex")


def cycle(boundary):
    adjacent = defaultdict(list)
    for a, b in boundary:
        adjacent[a].append(b)
        adjacent[b].append(a)
    if any(len(options) != 2 for options in adjacent.values()):
        return None
    start = min(adjacent)
    order = [start, min(adjacent[start])]
    while True:
        previous, current = order[-2:]
        after = next(x for x in adjacent[current] if x != previous)
        if after == start:
            return order if len(order) == len(adjacent) else None
        order.append(after)


def owner_loops(cfg, center):
    boundary = dual_face(cfg, center, 0)
    seen = {boundary}
    yield 1, cycle(boundary)
    for size in range(2, max(LENGTHS) + 1):
        adjacent = set()
        for a, b in boundary:
            for left, right in ((a, b), (b, a)):
                slot = next(i for i in range(3) if peer(cfg, 202, left, i)[0] == right)
                adjacent.add(dual_face(cfg, left, slot))
        for additional in sorted(adjacent - seen, key=lambda face: sorted(face)):
            trial = boundary ^ additional
            if (path := cycle(trial)) is not None:
                seen.add(additional)
                boundary = trial
                break
        else:
            raise ValueError("No simple expansion of the registered dual polygon")
        if size in LENGTHS:
            yield size, path


@cache
def odd_path(start, end):
    queue = deque([(start,)])
    while queue:
        path = queue.popleft()
        if path[-1] == end:
            if len(path) % 2 == 0:
                return path
        else:
            queue.extend((*path, q) for q in NB[path[-1]] if q not in path)
    raise ValueError("No odd path between the actual gateway ports")


def port_loop(cfg, geometry, owners):
    addresses = []
    for i, owner in enumerate(owners):
        previous, after = owners[i - 1], owners[(i + 1) % len(owners)]
        slots = {peer(cfg, 202, owner, j)[0]: j for j in range(3)}
        a, b = (geometry(owner)[slots[other]] for other in (previous, after))
        addresses.extend((owner, p) for p in odd_path(a, b))
    # Put a registered internal seam in the first matching between dimers.
    if all(
        addresses[i][0] != addresses[(i + 1) % len(addresses)][0]
        for i in range(1, len(addresses), 2)
    ):
        addresses = addresses[1:] + addresses[:1]
    assert len(addresses) == len(set(addresses)) and len(addresses) % 2 == 0
    for (a, p), (b, q) in zip(addresses, addresses[1:] + addresses[:1], strict=True):
        if a == b:
            assert q in NB[p]
        else:
            other, back = peer(cfg, 202, a, geometry(a).index(p))
            assert (other, geometry(b)[back]) == (b, q)
    return addresses


class Station:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.bins = 0

    def read(self, probabilities):
        p = np.asarray(probabilities, dtype=float)
        if min(p) < -1e-13 or abs(sum(p) - 1) > 2e-13:
            raise ValueError("Incomplete signed comparison bank")
        p = np.maximum(0, p)
        self.bins += len(p)
        return self.rng.multinomial(SHOTS, p / sum(p)).tolist()


def read_complex(row):
    return complex(*[(r[0] - r[1]) / SHOTS for r in row])


def mode(size, winding):
    sites = np.arange(size // 2)
    return np.repeat(np.exp(2j * np.pi * winding * sites / len(sites)), 2) / sqrt(size)


def space(station, source):
    dimer = source.reshape(-1, 2).sum(axis=1) / sqrt(2)
    left, right = dimer[: 2 * (len(dimer) // 2) : 2], dimer[1::2]
    resolved = len(left) * 2 / len(dimer)
    rows = []
    for phase in (1, -1j):
        clicks = [
            float(np.sum(abs(left + sign * phase * right) ** 2) / 2) for sign in (1, -1)
        ]
        rows.append(station.read([*clicks, 1 - sum(clicks)]))
    return rows, read_complex(rows) / resolved


def project(word):
    # Retain the actual endpoints on the positive branch of each sharp SWAP.
    # Its native one-shot booking is idle, as verified against the seam law.
    between = (word[1::2] + np.roll(word[::2], -1)) / 2
    dimer = (between + np.roll(between, 1)) / 2
    return np.repeat(dimer, 2)


def check_project(word):
    # Independently apply each individual retained projection to the port-
    # resolved one-excitation basis. Opposite order within a matching commutes.
    expected = word.copy()
    for parity in (1, 0):
        for a in reversed(range(parity, len(word), 2)):
            b = (a + 1) % len(word)
            expected[a] = expected[b] = (expected[a] + expected[b]) / 2
    np.testing.assert_allclose(project(word), expected, atol=2e-14, rtol=0)


def temporal(station, source, translated=False):
    case = {}
    target = source.copy()
    refusals = []
    for step in range(1, max(STOPS) + 1):
        before = np.vdot(target, target).real
        target = np.roll(target, -2) if translated else project(target)
        admitted = np.vdot(target, target).real
        refusals.append((before - admitted) / 2)
        if step not in STOPS:
            continue
        amplitude = np.vdot(source, target)
        other = (admitted - abs(amplitude) ** 2) / 2
        case[str(step)] = [
            station.read(
                [
                    *(abs(1 + sign * phase * amplitude) ** 2 / 4 for sign in (1, -1)),
                    other,
                    *refusals,
                ]
            )
            for phase in (1, -1j)
        ]
    return case


def pulse(station, size):
    destination = np.zeros(size)
    destination[:2] = 1 / sqrt(2)
    refused, reads = [], {}
    for step in range(1, max(STOPS) + 1):
        before = np.vdot(destination, destination).real
        destination = project(destination)
        refused.append(before - np.vdot(destination, destination).real)
        if step in STOPS:
            reads[str(step)] = station.read([*abs(destination) ** 2, *refused])
    assert abs(sum(reads["1"][2:size]) / SHOTS - 1 / 8) < RADIUS
    return reads


def mixed(station, addresses):
    i = next(
        i
        for i in range(1, len(addresses), 2)
        if addresses[i][0] == addresses[(i + 1) % len(addresses)][0]
    )
    j = (i + 1) % len(addresses)
    p, q = addresses[i][1], addresses[j][1]
    turn = operators(p, q, 1)[0][:3, :3].real
    # Keep the same calibrated fixed-axis host for both measured windings.
    host = np.array(
        [turn[2, 1] - turn[1, 2], turn[0, 2] - turn[2, 0], turn[1, 0] - turn[0, 1]]
    )
    host /= np.linalg.norm(host)
    axis = int(np.argmin(abs(host)))
    excitation = np.eye(3)[axis] - host[axis] * host
    excitation /= np.linalg.norm(excitation)
    cross = np.cross(host, excitation)
    detectors = [(excitation + sign * cross) / sqrt(2) for sign in (1, -1)]
    np.testing.assert_allclose(turn @ host, host, atol=2e-14, rtol=0)
    blank = np.outer(host, host)
    np.testing.assert_array_equal(blank - blank.T, 0)
    results = []
    conditional, pure = [], []
    for winding in (1, 2):
        start = mode(len(addresses), winding)
        wave = start[i] * np.outer(excitation, host) + start[j] * np.outer(
            host, excitation
        )
        minus = turn @ ((wave - wave.T) / 2) @ turn.T
        weight = float(np.vdot(minus, minus).real)
        probabilities = [abs(np.vdot(np.outer(host, d), minus)) ** 2 for d in detectors]
        assert weight > 0
        np.testing.assert_allclose(sum(probabilities), weight / 2, atol=2e-14, rtol=0)
        bank = station.read([*probabilities, weight / 2, 1 - weight])
        conditional.append(float((probabilities[0] - probabilities[1]) / (weight / 2)))
        normalized = minus.ravel() / sqrt(weight)
        pure.append(np.outer(normalized, normalized.conj()))
        admitted = bank[0] + bank[1]
        mean = (bank[0] - bank[1]) / admitted
        radius = sqrt(2 * log(2 * 2**18 / 0.01) / admitted)
        assert abs(mean - conditional[-1]) < radius
        results.append(
            {
                "winding": winding,
                "first_negative_probability": weight,
                "counts": bank,
                "conditioned_receiver_mean": mean,
                "conditioned_mean_radius_99": radius,
            }
        )
    np.testing.assert_allclose(*conditional, atol=2e-14, rtol=0)
    np.testing.assert_allclose(*pure, atol=2e-14, rtol=0)
    return {
        "chosen_contact": (i, j),
        "native_turn_angle": float(np.arccos(np.clip((np.trace(turn) - 1) / 2, -1, 1))),
        "exact_signed_receiver_mean_both_windings": conditional[0],
        "windings": results,
    }


def panel(station, addresses):
    observations = []
    size = len(addresses)
    for polarization in ("first", "second"):
        # The projector acts alike on either orthogonal polarization. Distinct
        # launches use independent detector banks rather than copied outcomes.
        for winding in (0, 1, 2):
            q = 2 * np.pi * winding / (size // 2)
            source = mode(size, winding)
            spatial, wavelength = space(station, source)
            assert abs(wavelength - np.exp(1j * q)) < 2 * RADIUS
            check_project(source)
            native = temporal(station, source)
            control = temporal(station, source, translated=True)
            eigenvalue = (1 + np.cos(q)) / 2
            for stop in STOPS:
                np.testing.assert_allclose(
                    read_complex(native[str(stop)]),
                    eigenvalue**stop,
                    atol=2 * RADIUS,
                    rtol=0,
                )
                np.testing.assert_allclose(
                    read_complex(control[str(stop)]),
                    np.exp(1j * q * stop),
                    atol=2 * RADIUS,
                    rtol=0,
                )
            a, b = (read_complex(native[str(stop)]).real for stop in (16, 32))
            residual = [
                b - RADIUS - 2 * (abs(a) + RADIUS) ** 2 + 1,
                b + RADIUS - 2 * max(0.0, abs(a) - RADIUS) ** 2 + 1,
            ]
            if winding:
                assert residual[0] > 0
            observations.append(
                {
                    "polarization": polarization,
                    "winding": winding,
                    "spatial": spatial,
                    "native": native,
                    "supplied_control": control,
                    "cosine_residual_99": residual,
                }
            )
    return {"winding_banks": observations, "addressed_pulse": pulse(station, size)}


def run(protocol):
    cfg = sim.read_protocol(protocol)
    geometry = sim.certified_gateways(cfg, 202)
    with np.load(TAPE, allow_pickle=False) as tape:
        meta = json.loads(str(tape["metadata"]))
        assert meta["level"] == 202
        center = int(meta["center"])
    labs = [Station(seed) for seed in SEEDS]
    rows = []
    for faces, owners in owner_loops(cfg, center):
        addresses = port_loop(cfg, geometry, owners)
        for (_, p), (_, q) in zip(
            addresses, addresses[1:] + addresses[:1], strict=True
        ):
            np.testing.assert_allclose(
                operators(p, q, 0)[0][:3, :3], np.eye(3), atol=2e-14, rtol=0
            )
        rows.append(
            {
                "dual_faces": faces,
                "owners": len(owners),
                "ports": [[str(a), p] for a, p in addresses],
                "stations": [panel(lab, addresses) for lab in labs],
                "active_negative": [mixed(lab, addresses) for lab in labs]
                if faces == 1
                else [],
            }
        )
    assert sum(lab.bins for lab in labs) < 2**18
    return {
        "level": 202,
        "seeds": SEEDS,
        "shots_per_bank": SHOTS,
        "simultaneous_99_radius": RADIUS,
        "geometry_tape_sha256": sha256(TAPE.read_bytes()).hexdigest(),
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "loops": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    receipt = HERE / "records.json.gz"
    if args.write:
        with receipt.open("xb") as out:
            out.write(gzip.compress(payload, mtime=0))
    elif gzip.decompress(receipt.read_bytes()) != payload:
        raise ValueError("Retained dispersion records differ")
    print([(row["owners"], len(row["ports"])) for row in result["loops"]])


if __name__ == "__main__":
    main()
