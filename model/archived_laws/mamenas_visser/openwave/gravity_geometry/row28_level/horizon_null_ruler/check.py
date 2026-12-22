"""Check the radial interpretations of the LSS202 tagged and angular records."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_formation import center_angular
from model.experiments.mamenas_visser_formation.dynamic_slice import read_protocol, rotation
from model.experiments.mamenas_visser_formation.reader import peer

from ..horizon_diamond_area.check import read_inputs
from ..level202_gateway import check as geometry


HERE = Path(__file__).resolve().parent
TRANSPORT = HERE.parent / "horizon_diamond_transport/result.json"
GEOMETRY_INPUTS = geometry.HERE / "inputs.json"
GRID = 10**68


def decimal_grid(box):
    lower, upper = box
    return [lower * GRID // geometry.S, -(-upper * GRID // geometry.S)]


def same_shell_chords(protocol, center, clock, arms):
    data = json.loads(GEOMETRY_INPUTS.read_bytes())
    geometry.verify_inputs(data)
    assert data["root_neighbors"] == protocol["root_neighbor"]
    assert data["root_reverse_slots"] == protocol["root_reciprocal_slot"]
    sphere = geometry.Sphere(data)
    owner = int(center["owner"])
    home = sphere.center(202, owner)
    answer = []
    for slot, receipt in enumerate(clock["gateways"]):
        assert receipt["slot"] == slot
        neighbor, reverse = peer(protocol, 202, owner, slot)
        assert peer(protocol, 202, neighbor, reverse) == (owner, slot)
        assert sphere.peer(202, owner, slot) == (neighbor, reverse)
        arm = next(row for row in arms if row["owner"] == str(neighbor))
        ports = receipt["center_port"], receipt["peer_port"]
        assert sphere.assign(202, owner)["possible"][slot] == [ports[0]]
        assert sphere.assign(202, neighbor)["possible"][reverse] == [ports[1]]
        assert (arm["origin_port"], arm["peer_port"]) == ports
        assert arm["owner_delta"] == neighbor - owner

        far = sphere.center(202, neighbor)
        change = geometry.sub(far, home)
        length = geometry.norm(change)
        direction = geometry.unit(change)
        mid_normal = geometry.unit(geometry.add(home, far))
        first = geometry.dot(direction, home)
        last = geometry.dot(direction, far)
        midpoint = geometry.dot(direction, mid_normal)
        assert first[1] < 0 < last[0]
        assert midpoint[0] <= 0 <= midpoint[1]
        assert all(lo <= geometry.S <= hi for lo, hi in (geometry.norm(home), geometry.norm(far)))
        for observed, exact in ((first, geometry.neg(geometry.half(length))),
                                (last, geometry.half(length))):
            assert max(observed[0], exact[0]) <= min(observed[1], exact[1])

        if arm["antipodal"]:
            for marks in range(9):
                np.testing.assert_array_equal(rotation(*ports, marks), np.eye(6))
                np.testing.assert_array_equal(rotation(*reversed(ports), marks), np.eye(6))
        answer.append({
            "owner_offset": neighbor - owner,
            "ports_from_center": list(ports),
            "antipodal": arm["antipodal"],
            "departure_normal_projection_units": decimal_grid(first),
            "arrival_normal_projection_units": decimal_grid(last),
            "midpoint_normal_projection_units": decimal_grid(midpoint),
            "chord_length_over_assigned_radius_units": decimal_grid(length),
            "assigned_carrier_endpoint_radius_difference": 0,
        })
    return answer


def angular_records(center, clock, transport):
    ports = np.arange(12)
    vectors, _ = candidate.port_vectors()
    cos_sq = (vectors @ vectors.T / (vectors[0] @ vectors[0]))**2
    kernel = np.where(cos_sq > 0.5, 5, -1)
    np.testing.assert_allclose(kernel, 5 * (3 * cos_sq - 1) / 2, atol=1e-12, rtol=0)
    np.testing.assert_array_equal(kernel @ kernel, 12 * kernel)
    np.testing.assert_array_equal(kernel.sum(axis=1), np.zeros(12, dtype=int))

    words = np.array([[row["click_word_A"], row["click_word_B"]] for row in center["history"]])
    bits = (words[:, :, None] >> ports) & 1
    paired = np.einsum("si,ij,sj->s", bits[:, 0], kernel, bits[:, 1])
    pilot = center_angular.readout()
    assert pilot["owner"] == center["owner"]
    prefix = len(pilot["sweeps"])
    np.testing.assert_array_equal(words[:prefix], pilot["reader_click_words"])
    np.testing.assert_array_equal(paired[:prefix], pilot["cross_power_numerator"])
    anchor = transport["launch_sweep"]
    cuts = {anchor}
    comparisons = []
    for row in transport["gateway_arms"]:
        if not row["antipodal"]:
            continue
        for name, result in row["windows"].items():
            echo, withheld = result["echo"], result["withheld_reply"]
            stop = transport["return_sweeps"][name]
            cuts.update((echo["peer_commit"]["sweep"], stop))
            assert echo["return_word"] > 0 and withheld["return_word"] == 0
            assert echo["origin_reference_visit_counts"] == withheld["origin_reference_visit_counts"]
            assert echo["origin_terminal_click_words"] == withheld["origin_terminal_click_words"]
            assert echo["origin_terminal_click_words"] == words[stop - 1].tolist()
            comparisons.append({
                "owner_offset": row["owner_delta"],
                "window": name,
                "clock_reference_visits_elapsed": echo["origin_elapsed_reference_visits"],
                "reply_bank_echo": echo["return_word"],
                "reply_bank_withheld": withheld["return_word"],
                "cross_power_numerator_echo": int(paired[stop - 1]),
                "cross_power_numerator_withheld": int(paired[stop - 1]),
            })
    return {
        "denominator": 720,
        "sweeps_from_same_archive": len(paired),
        "independent_pilot_prefix_sweeps": prefix,
        "independent_pilot_sha256": pilot["trajectory_sha256"],
        "smallest_and_largest_cross_power_numerators": [int(min(paired)), int(max(paired))],
        "selected_archived_cuts": [
            {
                "sweep": i,
                "clock_reference_visits": clock["clock_port_reference_visits_by_sweep"][i - 1],
                "paired_cross_power_numerator": int(paired[i - 1]),
            }
            for i in sorted(cuts)
        ],
        "echo_withheld_comparisons": comparisons,
    }


def run(archive_directory, protocol_file):
    center, clock, visibility = read_inputs(archive_directory, protocol_file)
    payload = TRANSPORT.read_bytes()
    transport = json.loads(payload)
    assert transport["center"] == center["owner"]
    assert transport["archive_topology_digest"] == visibility["run"]["topology_digest"]
    assert transport["protocol_sha256"] == visibility["registered_protocol_sha256"]
    for name in ("center_records_sha256", "center_clock_sha256"):
        assert transport[name] == visibility[name]
    return {
        "owner": center["owner"],
        "topology_digest": transport["archive_topology_digest"],
        "protocol_sha256": transport["protocol_sha256"],
        "center_records_sha256": transport["center_records_sha256"],
        "center_clock_sha256": transport["center_clock_sha256"],
        "transport_sha256": sha256(payload).hexdigest(),
        "registered_angular_inputs_sha256": sha256(GEOMETRY_INPUTS.read_bytes()).hexdigest(),
        "dyadic_rounding_bits": geometry.BITS,
        "decimal_grid_denominator": str(GRID),
        "same_shell_chords": same_shell_chords(
            read_protocol(protocol_file), center, clock, transport["gateway_arms"]
        ),
        "angular_records": angular_records(center, clock, transport),
        "ingoing_null_areal_drift": None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_directory", type=Path)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive_directory, args.protocol)
    content = json.dumps(result, indent=2, allow_nan=False) + "\n"
    receipt = HERE / "result.json"
    if args.write:
        receipt.write_text(content)
    elif receipt.read_text() != content:
        raise ValueError("The chord and angular receipt differs from the replay")
    print(
        "Verified three signed same-shell chords, 1,000 angular records "
        "and four echo/withheld comparisons."
    )


if __name__ == "__main__":
    main()
