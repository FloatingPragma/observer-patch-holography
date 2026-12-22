"""Repeat native cold optical rebooking across two ranged owner contacts."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reference import operators
from .....gravity_geometry.row28_level.level202_gateway import check
from .....row_29.emission_reception.measure import TOL, clock
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import enroll
from ..cold_optical_rebooking.__main__ import OUT as LAST
from ..retained_momentum_aperture.__main__ import reference_phase, spatial_components
from ..retained_optical_arrival.__main__ import apparatus, candidate_routes
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
STARTS = 2**32
FAMILY = 16384
SEEDS = (390331, 390347)
PARITY = np.array([1, -1, 1, -1])
SHIFT = np.array([[.5, .25], [0, .5]])
REVERSE = np.full((2, 2), .25)


def extended_paths(topology):
    owners = topology["enrolled_owners"]
    local = {frozenset(edge) for edge in law.LABELLING}
    links = topology["enrolled_links"]

    def clear(owner, port):
        return not ((owners[owner]["sector_word"] >> port) & 1)

    paths = []
    for i, (_, base) in enumerate(candidate_routes(topology)):
        for orientation, path in enumerate((base, base[::-1])):
            first, _, relay, pickup = path
            middle = relay[0]
            for a, b, _, _, p, q, _ in links:
                if middle == b:
                    a, b, p, q = b, a, q, p
                if a != middle or b == first[0] or not clear(a, p) or not clear(b, q):
                    continue
                if frozenset((pickup[1], p)) not in local:
                    continue
                if not (clear(b, relay[1]) and clear(b, pickup[1])):
                    continue
                for end in range(12):
                    if frozenset((q, end)) in local and clear(b, end):
                        paths.append((2*i + orientation, path + ((a, p), (b, q), (b, end))))
    assert len(paths) == 6
    return paths


def ranges(path, owners, geometry):
    owner_triplet = (path[1][0], path[2][0], path[5][0])
    centers = [geometry.center(202, int(owners[k]["address"])) for k in owner_triplet]
    spans = [check.norm(check.sub(b, a)) for a, b in zip(centers[:-1], centers[1:], strict=True)]
    assert all(hi >= lo > 0 for lo, hi in spans)
    assert spans[1][0] > spans[0][1]
    ratio = check.divided(spans[1], spans[0])
    return {
        "owner_rows": [owners[i]["row"] for i in owner_triplet],
        "geometric_chord_intervals_times_fixed_point_scale": [[str(lo), str(hi)] for lo, hi in spans],
        "fixed_point_scale_power_of_two": check.BITS,
        "chord_midpoints_in_sphere_radius_units": [(lo+hi)/(2*check.S) for lo, hi in spans],
        "second_to_first_midpoint_ratio": (ratio[0]+ratio[1])/(2*check.S),
    }


def certify_positive_words(path, modes):
    ground, lower = modes[:, (0, 1)].T
    expected = ((0, 0), (0, 1), (1, 0))
    basis = [np.outer(r, s) for r, s in product((ground, lower), repeat=2)]
    for left, right in zip(path[1:-1], path[2:], strict=True):
        turn = sum(operators(left[1], right[1], 0))
        np.testing.assert_allclose(turn, np.eye(6), atol=TOL, rtol=0)
        for i, j in expected:
            source = basis[2*i+j]
            result = turn @ ((source + source.T)/2) @ turn.T
            np.testing.assert_allclose(result, (basis[2*i+j] + basis[2*j+i])/2, atol=TOL, rtol=0)
    first = np.array([[.5, .5, 0], [.5, .5, 0], [0, 0, 1]])
    second = np.array([[1, 0, 0], [0, .5, .5], [0, .5, .5]])
    np.testing.assert_array_equal((first @ second)[1:, :2], SHIFT)
    np.testing.assert_array_equal((second @ first)[1:, :2], REVERSE)


def route_transfers():
    """Follow support on the full six-position path and record each cold cut."""
    size = 6
    gates = []
    for place in range(size-1):
        step = np.eye(size)
        step[place:place+2, place:place+2] = .5
        gates.append(step)
    cohort = np.eye(size)[:, :2]
    powers = []
    for place in range(4):
        incoming = cohort
        cohort = gates[place] @ gates[place+1] @ incoming
        cohort[place] = 0
        stop = slice(place+1, place+3)
        np.testing.assert_array_equal(cohort[:place+1], 0)
        np.testing.assert_array_equal(cohort[place+3:], 0)
        powers.append(cohort[stop])
        if place == 1:
            parked = cohort[-2:]
    reverse = (gates[-1] @ gates[-2] @ incoming)[-2:]
    np.testing.assert_array_equal(reverse, REVERSE @ np.linalg.matrix_power(SHIFT, 3))
    np.testing.assert_array_equal(parked, 0)
    return powers, reverse, parked


def movement_law(aperture, phase, steps, transfers):
    controls = {}
    powers, reverse, parked = transfers
    power = powers[steps-1]
    np.testing.assert_array_equal(power, 2.**(-steps) * np.array([[1., steps/2], [0., 1.]]))
    for label, mark in (("forward_phase", phase), ("reverse_phase", phase.conjugate())):
        inlet = aperture * np.array([1, mark])
        controls[label] = (inlet @ power.T)[:, None, :]
    if steps == 4:
        inlet = aperture * np.array([1, phase])
        controls["copied_input_address"] = np.stack([inlet[:, [i]] * power[:, i] for i in (0, 1)], axis=1)
        controls["reversed_last_bookings"] = (inlet @ reverse.T)[:, None, :]
        controls["parked_before_second_gateway"] = (inlet @ parked.T)[:, None, :]
    return controls


def terminal_law(packets):
    left, right = packets[..., 0], packets[..., 1]
    bright = abs(left-1j*right)**2/2
    dark = abs(left+1j*right)**2/2
    return np.stack((
        np.stack((bright, dark), axis=-1).sum(axis=1),
        np.stack((abs(left)**2, abs(right)**2), axis=-1).sum(axis=1),
    ))


def acquire(law_by_word, prep, rng):
    weights = law_by_word.sum(axis=(1, 2))
    nominal = np.c_[law_by_word.reshape(2, -1), 1-weights]
    heralds = rng.binomial(STARTS, prep, size=(2, len(prep)))
    counts = np.array([rng.multinomial(n, p) for n, p in zip(heralds.sum(axis=1), nominal, strict=True)])
    result = {
        "prepared_by_read_and_opening": heralds.tolist(),
        "terminal_Y_and_Z_counts_by_word_and_refusals": counts.tolist(),
    }
    y = counts[0, :-1].reshape(4, 2)
    admitted = y.sum(axis=1)
    if not np.any(admitted):
        assert not np.any(law_by_word)
        return result
    contrast = (y[:, 0] - y[:, 1])/admitted
    margin = np.sqrt(2*log(2*FAMILY/.01)/admitted)
    exact = (law_by_word[0, :, 0] - law_by_word[0, :, 1])/law_by_word[0].sum(axis=1)
    np.testing.assert_array_less(abs(contrast-exact), margin)
    result.update(conditional_Y=contrast.tolist(), simultaneous_99_radius=margin.tolist())
    return result


def verify_step(laws, panels, phase, steps):
    plus, minus = (laws[name] for name in ("forward_phase", "reverse_phase"))
    np.testing.assert_allclose(plus[0], minus[0, :, ::-1], atol=TOL, rtol=0)
    np.testing.assert_allclose(plus[1], minus[1], atol=TOL, rtol=0)
    numerator = plus[0, :, 0] - plus[0, :, 1]
    np.testing.assert_allclose(numerator * PARITY, phase.imag / (8*4**steps), atol=TOL, rtol=0)
    for sign, name in ((1, "forward_phase"), (-1, "reverse_phase")):
        record = panels[name]
        lower = sign * PARITY * np.array(record["conditional_Y"]) - np.array(record["simultaneous_99_radius"])
        assert lower.min() > .12
    if steps == 4:
        for name in ("copied_input_address", "reversed_last_bookings"):
            table = laws[name]
            np.testing.assert_allclose(table[0, :, 0], table[0, :, 1], atol=TOL, rtol=0)
            assert np.all(abs(np.array(panels[name]["conditional_Y"])) <= panels[name]["simultaneous_99_radius"])
        assert not np.any(laws["parked_before_second_gateway"])


def run():
    topology, source, *_ = enroll()
    old = LAST.read_bytes()
    predecessor = json.loads(gzip.decompress(old))
    frozen = json.loads(held.DESIGN.read_text())
    assert sha256(held.DESIGN.read_bytes()).hexdigest() == predecessor["held_design_sha256"]
    starts = tuple(s-1 for s in frozen["held_parked_sweeps"])
    owners = topology["enrolled_owners"]
    paths = extended_paths(topology)
    instruments = [apparatus(path[:4]) for _, path in paths]
    config = json.loads((check.HERE / "inputs.json").read_text())
    check.verify_inputs(config)
    geometry = check.Sphere(config)
    prepared = []

    def booking(**record):
        if record["lag"] != 0:
            return
        row = []
        for (_, path), (modes, _, _) in zip(paths, instruments, strict=True):
            stocks = np.array([record["native_material"][j, p] for j, p in path])
            refs = modes[:3, (1, 0, 0, 0, 0, 0, 0)].T.conj()
            row.append(float(np.clip(np.prod(abs(np.sum(stocks * refs, axis=1))**2), 0, 1)))
        prepared.append(row)

    checked = replay.run(starts, record_booking=booking, topology=topology, source=source)
    assert len(prepared) == 16
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    transfers = route_transfers()
    routes = []
    for (ancestor, path), (modes, gaps, turns), prep in zip(paths, instruments, np.array(prepared).T, strict=True):
        location = [[owners[j]["row"], p] for j, p in path]
        assert location[:4] == predecessor["oriented_routes"][ancestor]["ports"]
        certify_positive_words(path, modes)
        aperture = spatial_components(modes, turns)["gateway"]
        phase = reference_phase(modes, gaps, turns)
        terminal_reference = [sum(operators(path[2][1], path[3][1], bit)) for bit in (0, 1)]
        np.testing.assert_allclose(terminal_reference, turns[2], atol=TOL, rtol=0)
        stations = []
        for lab in labs:
            clocks = clock(lab, modes, (turns[0], turns[1], terminal_reference))
            assert all(side[0]["interval"][0] < gaps[1] < side[0]["interval"][1] for side in clocks)
            stop_records = []
            for steps in range(1, 5):
                vectors = movement_law(aperture, phase, steps, transfers)
                laws = {name: terminal_law(packet) for name, packet in vectors.items()}
                panels = {name: acquire(law_by_word, prep, lab) for name, law_by_word in laws.items()}
                verify_step(laws, panels, phase, steps)
                stop_records.append(panels)
            stations.append({"source_and_third_owner_clock_records": clocks, "cold_reads_by_stop": stop_records})
        routes.append({
            "path": location, "ranges": ranges(path, owners, geometry),
            "third_owner_reference_ports": [path[2][1], path[3][1]],
            "preparation_fractions": prep.tolist(), "stations": stations,
        })
    return {
        "earlier_cold_rebooking_receipt_sha256": sha256(old).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archive_sign_bits_checked": checked["original_distinct_comparison_bits_checked"],
        "archive_terminal_bits_checked": checked["original_terminal_bits_checked"],
        "seeds": SEEDS, "starts_per_setting_and_held_opening": STARTS,
        "emission_and_first_gateway_sign_words": tuple(product((0, 1), repeat=2)),
        "routes": routes,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    encoded = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(encoded, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), json.loads(encoded))
    print("Repeated cold translation through three owners on", len(result["routes"]), "held paths")
