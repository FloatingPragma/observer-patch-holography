"""Read the phase of an active retained branch against a second moving mark."""

import argparse
import gzip
from hashlib import sha256
import json
from math import asin, log, sqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.lss202_records import (
    RecordArchive,
    open_source,
)
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import operators

from ..retained_dispersion import measure as quiet


HERE = Path(__file__).resolve().parent
STOPS = (4, 8, 16)
WINDINGS = (0, -2, -1, 1, 2)
SEEDS = (2026113059, 2026113097)
SHOTS = 2**44
CONFIDENCE_LOG = log(2 * 2**15 / 0.01)
CLOCK_CONTROL = 0.167


class Station:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.banks = 0

    def draw(self, probabilities):
        weights = np.array(probabilities, dtype=float)
        if min(weights) < -2e-14 or abs(weights.sum() - 1) > 2e-13:
            raise ArithmeticError("Incomplete disposition bank")
        weights = np.maximum(weights, 0)
        self.banks += 1
        return self.rng.multinomial(SHOTS, weights / weights.sum()).tolist()


def signed_read(counts):
    plus, minus = counts[:2]
    admitted = plus + minus
    if admitted == 0:
        raise ArithmeticError("Receiver did not resolve any admitted alternatives")
    return (plus - minus) / admitted, sqrt(2 * CONFIDENCE_LOG / admitted)


def read_complex(banks):
    (x, dx), (y, dy) = map(signed_read, banks)
    return complex(x, y), sqrt(dx**2 + dy**2)


def validate_loop(cfg, geometry, addresses):
    if (
        len(addresses) < 8
        or len(addresses) % 2
        or len(set(addresses)) != len(addresses)
    ):
        raise ValueError("Supply a simple, even native loop with at least eight ports")
    # A native internal contact must lie in the matching between dimers.
    if all(
        addresses[i][0] != addresses[(i + 1) % len(addresses)][0]
        for i in range(1, len(addresses), 2)
    ):
        addresses = addresses[1:] + addresses[:1]
    for (a, p), (b, q) in zip(addresses, addresses[1:] + addresses[:1], strict=True):
        if not (0 <= p < 12 and 0 <= q < 12):
            raise ValueError("Port outside local native geometry")
        if a == b:
            if q not in quiet.NB[p]:
                raise ValueError("Unregistered local seam in route")
        else:
            other, back = peer(cfg, 202, a, geometry(a).index(p))
            if (other, geometry(b)[back]) != (b, q):
                raise ValueError("Unregistered reciprocal gateway in route")
    return addresses


def pivot_and_receiver(addresses):
    size = len(addresses)
    a = next(
        i for i in range(1, size, 2) if addresses[i][0] == addresses[(i + 1) % size][0]
    )
    b = (a + 1) % size
    end = next(
        (b + d) % size
        for d in range(1, size)
        if addresses[(b + d) % size][0] != addresses[b][0]
    )
    return a, b, end


def native_axes(addresses, a, b):
    p, q = addresses[a][1], addresses[b][1]
    turn = sum(operators(p, q, 1))[:3, :3]
    np.testing.assert_allclose(turn.imag, 0, atol=2e-14, rtol=0)
    turn = turn.real
    g = np.array(
        [turn[2, 1] - turn[1, 2], turn[0, 2] - turn[2, 0], turn[1, 0] - turn[0, 1]]
    )
    g /= np.linalg.norm(g)
    x = np.eye(3)[np.argmin(abs(g))]
    x = x - np.dot(x, g) * g
    x /= np.linalg.norm(x)
    y = np.cross(g, x)
    np.testing.assert_allclose(turn @ g, g, atol=2e-14, rtol=0)
    np.testing.assert_allclose(turn.T @ turn, np.eye(3), atol=2e-14, rtol=0)
    return g, (x, y), turn


def full_tensor_check(ground, axis, turn):
    """Independently check the first complete word on its four affected ports."""
    x = np.array([0.3j, 0.3j, -0.4, -0.4])
    full = np.zeros((3,) * 4, dtype=complex)
    for i, coefficient in enumerate(x):
        local = [axis if j == i else ground for j in range(4)]
        full += coefficient * np.einsum("i,j,k,l->ijkl", *local)
    signed = (full - full.swapaxes(1, 2)) / 2
    returned = np.einsum("ij,kl,ajlb->aikb", turn, turn, signed)
    for a, b in ((0, 1), (2, 3)):
        returned = (returned + returned.swapaxes(a, b)) / 2
    coefficient = (x[1] - x[2]) / 4
    expected = np.zeros_like(returned)
    for i, sign in enumerate((1, 1, -1, -1)):
        local = [turn @ axis if j == i else ground for j in range(4)]
        expected += sign * coefficient * np.einsum("i,j,k,l->ijkl", *local)
    np.testing.assert_allclose(returned, expected, atol=2e-14, rtol=0)


def winding_mode(size, a, winding):
    dimer = np.arange(size // 2) - a // 2
    return np.repeat(np.exp(2j * np.pi * winding * dimer / len(dimer)), 2) / sqrt(size)


def spatial(station, source):
    dimer = source[::2] * sqrt(2)
    pairs = len(dimer) // 2
    left, right = dimer[0 : 2 * pairs : 2], dimer[1 : 2 * pairs : 2]
    result = []
    for phase in (1, 1j):
        two = [
            float(np.sum(abs(right + sign * phase * left) ** 2) / 2) for sign in (1, -1)
        ]
        result.append(station.draw([*two, 1 - sum(two)]))
    return result


def power(wave):
    return float(np.vdot(wave, wave).real)


def trajectories(size, a, b):
    # First active comparison acts on the enrolled pair alone. The rest of its
    # matching is disjoint. The second matching averages neighboring dimers.
    word = np.zeros(size)
    word[a], word[b] = 1, -1
    before = power(word)
    lost = []
    frames = {}
    for step in range(1, max(STOPS) + 1):
        if step == 1:
            word = np.repeat((word[::2] + word[1::2]) / 2, 2)
        else:
            quiet.check_project(word)
            word = quiet.project(word)
        after = power(word)
        lost.append(before - after)
        before = after
        if step in STOPS:
            frames[step] = (word.copy(), tuple(lost))
    return frames


def ramsey_probability(signal, reference, outside, refused, phase, copied):
    if copied:
        mean = (abs(signal) ** 2 + abs(reference) ** 2) / 4
        return [mean, mean, outside, *refused]
    return [
        *(abs(signal + sign * phase * reference) ** 2 / 4 for sign in (1, -1)),
        outside,
        *refused,
    ]


def phases_between(stops):
    values = []
    for a, b in zip(STOPS, STOPS[1:]):
        earlier, radius_a = read_complex(stops[str(a)])
        later, radius_b = read_complex(stops[str(b)])
        if min(abs(earlier) - radius_a, abs(later) - radius_b) <= 0:
            values.append(None)
            continue
        angle = float(np.angle(later * np.conj(earlier))) / (b - a)
        radius = (asin(radius_a / abs(earlier)) + asin(radius_b / abs(later))) / (b - a)
        values.append([angle, radius])
    return values


def run_ramsey(station, frames, source, a, b, end, control):
    signal_scale = (source[a] - source[b]) / 2
    reference_scale = 1 / (2 * sqrt(2))
    joint_scale = (abs(signal_scale) ** 2 + abs(reference_scale) ** 2) / 2
    refused_first = 1 - 2 * joint_scale
    all_stops = {}
    for step, (word, lost) in frames.items():
        relative = (
            np.exp(1j * CLOCK_CONTROL * (step - STOPS[0])) if control == "phase" else 1
        )
        left, right = relative * signal_scale * word[end], reference_scale * word[end]
        outside = joint_scale * (power(word) - abs(word[end]) ** 2)
        refused = [refused_first, *(joint_scale * x for x in lost)]
        all_stops[str(step)] = [
            station.draw(
                ramsey_probability(
                    left, right, outside, refused, phase, control == "copy"
                )
            )
            for phase in (1, 1j)
        ]
        expected = (
            0
            if control == "copy"
            else 2 * relative * signal_scale * reference_scale / (2 * joint_scale)
        )
        measured, radius = read_complex(all_stops[str(step)])
        if abs(expected - measured) > radius:
            raise ArithmeticError(
                "Ramsey sampler falls outside the declared simultaneous radius"
            )
    return {"stops": all_stops, "phase_slopes_99": phases_between(all_stops)}


def turn_bank(station, frames, end, axes, turn, parked):
    # Equal-energy Ramsey arms do not measure a common rotation. The terminal
    # local 45-degree analyzer measures it on the moving reference alone.
    x, y = axes
    frame, lost = frames[STOPS[0]]
    scale = 1 / 8
    admitted = scale * abs(frame[end]) ** 2
    ray = x if parked else turn @ x
    plus = abs(np.vdot((x + y) / sqrt(2), ray)) ** 2 * admitted
    outside = scale * power(frame) - admitted
    counts = station.draw(
        [plus, admitted - plus, outside, 1 - 2 * scale, *(scale * d for d in lost)]
    )
    return {"counts": counts, "receiver_mean_99": signed_read(counts)}


def archive_witness(path, owners):
    if path is None:
        with np.load(quiet.TAPE, allow_pickle=False) as tape:
            table = {int(x): i for i, x in enumerate(tape["owners"])}
            sector = tape["words"]
            clicks = tape["click_words"]
            rows = {
                owner: (
                    int(sector[table[owner]]),
                    [clicks[t, table[owner]].tolist() for t in (0, -1)],
                )
                for owner in owners
                if owner in table
            }
        return {
            "archived_trajectory_sha256": sha256(quiet.TAPE.read_bytes()).hexdigest()
        }, rows

    with open_source(path) as stream:
        archive = RecordArchive(stream)
        archive_id = archive.query([], [])
        rows = {}
        for owner in owners:
            row = archive.owner_record(owner, (1, archive.sweeps))
            rows[owner] = (
                row["sector_word"],
                [[n["click_word_A"], n["click_word_B"]] for n in row["history"]],
            )
        return {
            "record_hashes": archive_id["records_sha256"],
            "record_archive_radius": archive_id["radius"],
        }, rows


def fragment_witness(path):
    raw = path.read_bytes()
    if raw.startswith(b"\x1f\x8b"):
        raw = gzip.decompress(raw)
    data = json.loads(raw)
    run = data["run"]
    if run["level"] != 202 or run["arm"] != "native" or run["sweeps"] != 48:
        raise ValueError(
            "Supply first and last readings from a native level-202 formation run"
        )
    rows = {}
    for record in data["owners"]:
        history = {item["sweep"]: item for item in record["history"]}
        rows[int(record["owner"])] = (
            record["sector_word"],
            [
                [history[i]["click_word_A"], history[i]["click_word_B"]]
                for i in (1, run["sweeps"])
            ],
        )
    return {
        "fragment_sha256": sha256(raw).hexdigest(),
        "archive_uri": data.get("archive_uri"),
        "archive_etag": data.get("archive_etag"),
        "record_archive_radius": run["radius"],
        "topology_digest": run["topology_digest"],
        "record_hashes": run["records_sha256"],
    }, rows


def cycle_from_file(path):
    return [(int(a), int(p)) for a, p in json.loads(path.read_bytes())]


def run(protocol, records, cycle_files, fragments):
    cfg = sim.read_protocol(protocol)
    geometry = sim.certified_gateways(cfg, 202)
    with np.load(quiet.TAPE, allow_pickle=False) as tape:
        center = int(json.loads(str(tape["metadata"]))["center"])
    loops = [
        quiet.port_loop(cfg, geometry, owners)
        for _, owners in quiet.owner_loops(cfg, center)
    ]
    standard_loops = len(loops)
    loops.extend(cycle_from_file(path) for path in cycle_files)
    loops = [validate_loop(cfg, geometry, p) for p in loops]
    held_rows = {}
    fragment_ids = []
    for path in fragments:
        fragment_id, witnesses = fragment_witness(path)
        fragment_ids.append(fragment_id)
        for owner, row in witnesses.items():
            if owner in held_rows and held_rows[owner] != row:
                raise ValueError("Mismatched overlap between observer archives")
            held_rows[owner] = row
    archive, records = archive_witness(
        records, sorted({a for path in loops for a, _ in path} - held_rows.keys())
    )
    records.update(sorted(held_rows.items()))
    if fragment_ids:
        archive["archive_fragments"] = fragment_ids
    for path in loops[standard_loops:]:
        if any(a not in records or records[a][0] & (1 << p) for a, p in path):
            raise ValueError(
                "The added native loop needs a first-sector word on every port"
            )
    stations = tuple(Station(seed) for seed in SEEDS)
    loops_out = []
    for addresses in loops:
        a, b, end = pivot_and_receiver(addresses)
        frames = trajectories(len(addresses), a, b)
        ground, axes, turn = native_axes(addresses, a, b)
        for axis in axes:
            full_tensor_check(ground, axis, turn)
        labs = []
        for station in stations:
            winding_banks = []
            for winding in WINDINGS:
                source = winding_mode(len(addresses), a, winding)
                space = spatial(station, source)
                measured, radius = read_complex(space)
                if (
                    abs(measured - np.exp(2j * np.pi * winding / (len(addresses) // 2)))
                    > radius
                ):
                    raise ArithmeticError(
                        "Spatial Ramsey calibration did not resolve its winding"
                    )
                native = [
                    run_ramsey(station, frames, source, a, b, end, None) for _ in axes
                ]
                row = {
                    "winding": winding,
                    "spatial_counts": space,
                    "polarizations": native,
                }
                if winding == 1:
                    row["copied_path"] = run_ramsey(
                        station, frames, source, a, b, end, "copy"
                    )
                    row["phase_control"] = run_ramsey(
                        station, frames, source, a, b, end, "phase"
                    )
                winding_banks.append(row)
            labs.append(
                {
                    "windings": winding_banks,
                    "native_rotation": turn_bank(
                        station, frames, end, axes, turn, False
                    ),
                    "parked_rotation": turn_bank(
                        station, frames, end, axes, turn, True
                    ),
                }
            )
        sectors = [
            None if o not in records else (records[o][0] >> p) & 1 for o, p in addresses
        ]
        loops_out.append(
            {
                "addresses": [[str(o), p] for o, p in addresses],
                "first_active_contact": [a, b],
                "collector": end,
                "enrolled_found_in_archive": sum(x is not None for x in sectors),
                "formation_first_sector_labels": sectors,
                "active_native_turn_radians": float(
                    np.arccos(np.clip((np.trace(turn) - 1) / 2, -1, 1))
                ),
                "stations": labs,
            }
        )
    assert sum(station.banks for station in stations) < 2**15
    return {
        "level": 202,
        "seeds": SEEDS,
        "trials_per_bank": SHOTS,
        "clock_stops": STOPS,
        "planted_phase_per_word": CLOCK_CONTROL,
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "archive_source": archive,
        "formation_words": {str(owner): row for owner, row in records.items()},
        "loops": loops_out,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--records", help="LSS 202 record archive path or S3 URI")
    parser.add_argument(
        "--cycle-file",
        type=Path,
        action="append",
        default=[],
        help="JSON list of [decimal owner, port] pairs",
    )
    parser.add_argument(
        "--fragment",
        type=Path,
        action="append",
        default=[],
        help="Sparse LSS archive query with sector words and sweeps 1 and 48",
    )
    parser.add_argument("--receipt", type=Path, default=HERE / "records.json.gz")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol, args.records, args.cycle_file, args.fragment)
    content = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        with args.receipt.open("xb") as out:
            out.write(gzip.compress(content, mtime=0))
    elif content != gzip.decompress(args.receipt.read_bytes()):
        raise ValueError("Moving-reference records differ")
    print(
        [
            (len(row["addresses"]), row["enrolled_found_in_archive"])
            for row in result["loops"]
        ]
    )


if __name__ == "__main__":
    main()
