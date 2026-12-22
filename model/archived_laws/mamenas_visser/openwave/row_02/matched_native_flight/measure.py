"""Read standing and opposite-winding clocks on a matched native move tape."""

import argparse
import gzip
from itertools import permutations
import json
from math import asin, pi
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from ...observer_atlas.smart_batch.records import digest, radius
from ...row_20.independent_rod import measure as rod
from ..ranged_release import measure as ranged
from ..released_energy_receiver import coherent_store as store
from ..released_energy_receiver import control_reset as reset
from ..released_energy_receiver import long_native_work as native

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SHOTS = 2**48
SEEDS = (230761, 230767)
WINDINGS = (0, 1, -1, 2, -2)
TOL = 2e-11
I3 = np.eye(3)


def check(a, b):
    np.testing.assert_allclose(a, b, atol=TOL, rtol=0)


def longer_ring(ports):
    a, b, c = ports
    edges = set(native.law.LABELLING)
    for tail in permutations(sorted(set(range(12)) - {a, b, c}), 5):
        loop = (b, c, *tail)
        if all(
            tuple(sorted((x, y))) in edges
            for x, y in zip(loop, (*loop[1:], b), strict=True)
        ):
            return loop
    raise ValueError("No seven-port continuation through the receiving seam")


def accepted_contact(pulse):
    """Check the joint filter on vacuum, both one-mark slots and all orbitals."""
    check(pulse.imag, 0)
    pulse = pulse.real
    clear, marked = pulse[:3, :3], pulse[3:, 3:]
    u, v = np.eye(6)[:2]
    spans = [np.outer(u, v)]
    for ray in np.eye(6)[3:]:
        spans.extend([np.outer(ray, v), np.outer(u, ray)])
    rotate_clear_back = pulse.copy()
    rotate_clear_back[:3, :3] = clear.T
    rotate_clear_back[3:, 3:] = I3
    membership = []
    for ray in (v, u):
        membership.append(np.diag([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]) + np.outer(ray, ray))
    mark_only = np.eye(6)
    mark_only[3:, 3:] = marked
    for wave in spans:
        for sign in (-1, 1):
            booked = pulse if sign < 0 else np.eye(6)
            after = booked @ ((wave + sign * wave.T) / 2) @ booked.T
            if sign < 0:
                after = rotate_clear_back @ after @ rotate_clear_back.T
                expected = mark_only
            else:
                expected = np.eye(6)
            moved = membership[0] @ after @ membership[1]
            check(moved, sign * expected @ wave.T @ expected.T / 2)
            check(after - moved, expected @ wave @ expected.T / 2)
    return marked


def period(loop, settings, direction):
    n = len(loop)
    here = np.arange(n)
    turns = np.repeat(I3[None], n, axis=0)
    edges = range(n - 2, -1, -1) if direction == 1 else range(n - 1)
    deposits = []
    for i in edges:
        edge = tuple(sorted(loop[i : i + 2]))
        contrast = settings[edge]
        local = accepted_contact(native.formation.rotation(*edge, contrast))
        on_pair = (here == i) | (here == i + 1)
        turns[on_pair] = local @ turns[on_pair]
        here[on_pair] = 2 * i + 1 - here[on_pair]
        deposits.append([edge, contrast])
    check(here, (np.arange(n) + direction) % n)
    # The selected minus contributes a common sign in each exchange.
    assert (-1) ** len(deposits) == 1
    full = np.zeros((n, 3, n, 3))
    for i, out in enumerate(here):
        full[out, :, i, :] = turns[i]
    full = full.reshape(3 * n, 3 * n)
    check(full.T @ full, np.eye(3 * n))

    lap = I3.copy()
    for step in range(n):
        lap = turns[(step * direction) % n] @ lap
    rotvec = Rotation.from_matrix(lap).as_rotvec()
    mean_turn = Rotation.from_rotvec(rotvec / n).as_matrix()
    check(np.linalg.matrix_power(mean_turn, n), lap)
    frames = np.zeros((n, 3, 3))
    frame = I3.copy()
    for step in range(n):
        place = (step * direction) % n
        frames[place] = frame
        frame = turns[place] @ frame @ mean_turn.T
    check(frame, I3)
    e, vectors = np.linalg.eig(mean_turn)
    idx = np.argmin(np.angle(e))
    line = vectors[:, idx]
    line = line if abs(np.angle(e[idx])) > TOL else np.array([1, 1j, 0]) / np.sqrt(2)
    check(mean_turn @ line, e[idx] * line)
    return full, frames, line, complex(e[idx]), lap, deposits


def packets(unitary, frames, line, local_clock, direction):
    n = len(frames)
    sites = np.arange(n)
    guide = {}
    columns = frames @ line
    for k in WINDINGS:
        p = 2 * pi * k / n
        initial = (np.exp(1j * p * sites)[:, None] * columns / np.sqrt(n)).ravel()
        alt = (2 - 2 * np.cos(p)) / 10
        weights = {}
        for hold in (1, 2):
            after = np.linalg.matrix_power(unitary, hold) @ initial
            z = np.vdot(initial, after)
            check(z, (local_clock * np.exp(-1j * p * direction)) ** hold)
            orbital = np.einsum("xji,xj->xi", frames, after.reshape(n, 3))
            bins = np.arange(-(n // 2), n // 2 + 1)
            analyzer = np.exp(-2j * pi * np.outer(bins, sites) / n) / np.sqrt(n)
            material = (abs(analyzer @ orbital) ** 2).sum(axis=1)
            support = abs(analyzer @ (np.exp(-1j * p * sites) / np.sqrt(n))) ** 2
            assert material.argmax() == n // 2 + k and support.argmax() == n // 2 - k
            check([material.max(), support.max()], 1)
            weights[hold] = {
                "native": z,
                "even_control": z * np.exp(-1j * alt * hold),
                "independent_winding_bins": [k, -k],
            }
        guide[k] = weights
    # Confirm the held pulse physically goes to the next port on either schedule.
    pulse = np.zeros((n, 3), complex)
    pulse[0] = line
    moved = (unitary @ pulse.ravel()).reshape(n, 3)
    destination = int(np.argmax((abs(moved) ** 2).sum(axis=1)))
    assert destination == direction % n
    return guide, destination


def source_admission(amplitude, line):
    local = amplitude[..., reset.ADDRESS]
    b, c = local[:, :, 1], local[:, :, 2]
    check(c, np.array([1, -1, 1, -1])[:, None, None] * b)
    joint = b.reshape(4, 3, 3, 9)
    arrived = 2 * np.sum(abs(joint) ** 2, axis=(2, 3))
    passed = 2 * np.sum(abs(np.einsum("b,stbr->str", line.conj(), joint)) ** 2, axis=-1)
    total = np.sum(abs(local) ** 2, axis=(2, 3))
    return np.stack((total - arrived, arrived - passed, passed), axis=-1).clip(0)


def acquire(rng, launch_law, moves, value):
    admitted = rng.multinomial(SHOTS, launch_law.ravel()).reshape(launch_law.shape)
    prefixes = np.array([4.0**-step for step in range(moves)])
    losses = np.column_stack((prefixes / 2, prefixes / 4)).ravel()
    terminal = 4.0**-moves * (1 + np.array([1, -1]) * np.clip(value, -1, 1)) / 2
    stop_law = np.r_[losses, terminal]
    rows = np.array(
        [rng.multinomial(int(n), stop_law) for n in admitted[..., 2].ravel()]
    ).reshape(4, 3, -1)
    check(rows.sum(axis=-1), admitted[..., 2])
    final = rows[..., -2:].sum(axis=(0, 1))
    prior_minuses = np.arange(moves)
    # A wrong sign borrows zero on its final offer. A stay borrows one
    # and every previously successful exchange borrowed one.
    negative = np.r_[
        np.column_stack((prior_minuses, prior_minuses + 1)).ravel(), moves, moves
    ]
    return {
        "source_counts": admitted.tolist(),
        "continuation_counts": rows.tolist(),
        "clock_counts": final.tolist(),
        "pointer_quanta_borrowed_and_recovered": int(rows.sum(axis=(0, 1)) @ negative),
    }


def phase(x, y):
    a, b = (np.array(row["clock_counts"]) for row in (x, y))
    z = complex((a[0] - a[1]) / a.sum(), (b[0] - b[1]) / b.sum())
    error = np.hypot(radius(int(a.sum()), 2), radius(int(b.sum()), 2))
    assert abs(z) > error
    return float(np.angle(z)), asin(error / abs(z))


def even_interval(readings, spatial, size, hold, direction, control):
    standing, base_error = readings[0]
    results = {}
    for k in (1, 2):
        forward, forward_error = readings[k]
        reverse, reverse_error = readings[-k]
        phase_sum = forward + reverse - 2 * standing
        doubled = float(np.angle(np.exp(1j * phase_sum)))
        band = (forward_error + reverse_error + 2 * base_error) / (2 * hold)
        point = -doubled / (2 * hold)
        model = (2 - 2 * np.cos(2 * pi * k / size)) / 10 if control else 0
        assert abs(point - model) <= band
        if control:
            assert point - band > 0
        else:
            for q in (k, -k):
                read, error = readings[q]
                lo, hi = spatial[q]["interval"]
                p = (lo + hi) / 2
                diff = float(
                    np.angle(np.exp(1j * (read - standing + p * direction * hold)))
                )
                assert abs(diff) <= error + base_error + hold * (hi - lo) / 2
        results[k] = [point - band, point + band]
    return results


def ranged_loop(loop, rng):
    sites = set(loop)
    neighbors = {
        p: [
            (b if a == p else a)
            for a, b in native.law.LABELLING
            if p in (a, b) and {a, b} <= sites
        ]
        for p in sites
    }
    reads = []
    for a, b in zip(loop, (*loop[1:], loop[0]), strict=True):
        for x, y in ((a, b), (b, a)):
            pulse = rod.echo([x, y], neighbors, rng)
            assert pulse["roundtrip_ticks"] == 2 and pulse["wrong"] == 0
            reads.append({"edge": [x, y], "echo": pulse})
    cut = rod.echo(list(loop[:2]), neighbors, rng, cut=True)
    assert cut["erasures"] == rod.STARTS
    return {
        "edge_returns": reads,
        "cut": cut,
        "circumference_half_return_ticks": len(loop),
    }


def observe(rng, program, launch_law, loop, direction, spatial, lap_phase):
    result = {}
    for hold in (1, 2):
        blocks = {}
        for arm in ("native", "even_control"):
            reads = {}
            estimates = {}
            for k in WINDINGS:
                z = program[k][hold][arm]
                x, y = [
                    acquire(rng, launch_law, (len(loop) - 1) * hold, v)
                    for v in (z.real, z.imag)
                ]
                estimates[k] = phase(x, y)
                reads[k] = {
                    "x": x,
                    "y": y,
                    "phase": estimates[k],
                    "winding_on_each_completed_read": program[k][hold][
                        "independent_winding_bins"
                    ],
                }
            intervals = even_interval(
                estimates, spatial, len(loop), hold, direction, arm == "even_control"
            )
            standing, band = estimates[0]
            lo, hi = np.asarray(lap_phase["interval"]) * hold / len(loop)
            assert lo <= standing + band and hi >= standing - band
            blocks[arm] = {"clock_reads": reads, "even_gaps": intervals}
        result[hold] = blocks
    return result


def station(rng, loop, routes, held, amplitude, first_frame, source):
    rod_banks = ranged_loop(loop, rng)
    # Independently compare a phase standard with its single-step translation.
    p_reader = {}
    for q in WINDINGS:
        ray = np.exp(2j * pi * q * np.arange(len(loop)) / len(loop)) / np.sqrt(
            len(loop)
        )
        read = np.vdot(ray, np.roll(ray, -1))
        p_reader[q] = reset.clock(rng, float(np.angle(read)))
    pointer = reset.shuttle(reset.READY, 0)
    assert pointer[2] == 1 and reset.shuttle(pointer, 0) == reset.READY
    switch = {
        "clock": reset.clock(rng, reset.GAP),
        "before": reset.READY,
        "on_minus": pointer,
        "after_reset": reset.READY,
    }
    records = {}
    for stop, chosen in routes.items():
        wave = held[stop][source]
        population = (first_frame.conj().T @ wave @ first_frame).diagonal().real
        directions = {}
        for direction, (unitary, frames, line, e, lap, bookings) in chosen.items():
            prepared = source_admission(amplitude, line) * population[None, :, None]
            check(prepared.sum(), 1)
            program, localized = packets(unitary, frames, line, e, direction)
            # Use an independent complete orbital lap. Its principal phase
            # selects the branch used by the standing one-period comparison.
            lap_clock = reset.clock(rng, float(np.angle(np.vdot(line, lap @ line))))
            directions[direction] = {
                "number_of_appointments": len(bookings),
                "bookings": bookings,
                "localized_arrival": loop[localized],
                "independent_orbital_lap": lap_clock,
                "counts": observe(
                    rng, program, prepared, loop, direction, p_reader, lap_clock
                ),
            }
        records[stop] = directions
    return {
        "range": rod_banks,
        "independent_spatial_phase": p_reader,
        "pointer_work_per_minus": switch,
        "stops": records,
    }


def run(center, topology):
    excerpt = native.center_excerpt(center, topology)
    _, held = native.replay_center(excerpt)
    previous = json.loads(native.RECEIPT.read_text())
    prior = json.loads(gzip.decompress(ranged.RECEIPT.read_bytes()))
    assert previous["center_records_sha256"] == excerpt["archive_file_sha256"]
    assert prior["source_sha256"][center.name] == digest(center)
    banks = np.frombuffer(bytes.fromhex(excerpt["banks_hex"]), dtype="u1").reshape(
        1000, 33
    )
    out = []
    for selected, old in zip(previous["selected"], prior["routes"], strict=True):
        ports = selected["ports"]
        assert ports == old["launch_ports"]
        original_turns = tuple(
            native.formation.rotation(*e, native.SATURATED) for e in selected["edges"]
        )
        original = store.spectral_frames(original_turns)
        amp = reset.release(original_turns, original)
        circuits = []
        for loop in (ranged.ring(ports), longer_ring(ports)):
            routes = {}
            for stop in native.STOPS:
                settings = {
                    edge: int(word).bit_count()
                    for edge, word in zip(
                        native.law.LABELLING, banks[stop - 1, :30], strict=True
                    )
                }
                routes[stop] = {d: period(loop, settings, d) for d in (1, -1)}
            stations = [
                station(
                    np.random.default_rng([seed, *loop]),
                    loop,
                    routes,
                    held,
                    amp,
                    original[0][3:, 3:],
                    ports[0],
                )
                for seed in SEEDS
            ]
            circuits.append({"loop": loop, "stations": stations})
        out.append({"launch": ports, "circuits": circuits})
    files = (
        HERE / "DESIGN.md",
        Path(__file__),
        center,
        topology,
        ranged.RECEIPT,
        reset.RECEIPT,
        Path(rod.__file__),
    )
    return {
        "sha256": {p.name: digest(p) for p in files},
        "starts": SHOTS,
        "seeds": SEEDS,
        "winding_order": WINDINGS,
        "source_axes": [
            "old_sign_word",
            "initial_line",
            "aperture_refusal_or_line_refusal_or_admission",
        ],
        "continuation_bins": "wrong_sign, stay for each visit, then both completed quadrature signs",
        "routes": out,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    body = (
        json.dumps(
            run(opts.center, opts.topology), separators=(",", ":"), allow_nan=False
        )
        + "\n"
    ).encode()
    if opts.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != body:
        raise ValueError("Matched native flight replay differs from its receipt")
    print("Verified matched flight, signed winding and the parity-even gap comparison.")


if __name__ == "__main__":
    main()
