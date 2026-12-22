"""Replay a two-receiver retained tag on stocks from the LSS202 center cut."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..horizon_diamond_transport import replay as transport
from ..level202_gateway import check as geometry


RECEIPT = Path(__file__).with_name("result.json")
CUT = 130
PATH = ((-2, 1), (1, 2), (1, 11), (1, 0), (0, 3))
STOPS = (1, 4)
TOLERANCE = 3e-13


def normalized(ray):
    return ray / np.linalg.norm(ray)


def background(archive, protocol_path):
    records, clock, hashes = transport.archive_inputs(archive)
    [observer] = records["owners"]
    center = int(observer["owner"])
    origin = json.loads(transport.RUN_RECEIPT.read_bytes())["summary"]
    for field in ("topology_digest", "records_sha256", "level", "sweeps", "center", "arm"):
        assert origin[field] == records["run"][field]
    assert clock["owner"] == str(center)
    assert clock["topology_digest"] == origin["topology_digest"]
    assert clock["source_array_hashes"] == origin["records_sha256"]
    source_hash = sha256(protocol_path.read_bytes()).hexdigest()
    bound = json.loads(transport.RECEIPT.read_bytes())
    assert source_hash == bound["protocol_sha256"]
    protocol = transport.sim.read_protocol(protocol_path)
    _, core, inner, outer, outgoing, _ = transport.local_cut(protocol, center)
    path = tuple((center + offset, port) for offset, port in PATH)
    # Keep every receiver of the probe, every endpoint of a center record, and
    # their nontrivial gateway partners. The supplied launch discards its stock.
    read_owners = {owner for owner, _ in path[1:]} | {g.other(center) for g in outgoing}
    active_pairs = [
        {gate.left, gate.right} for gate in inner
        if not gate.antipodal and {gate.left, gate.right} & read_owners
    ]
    owners = read_owners.union(*active_pairs)
    for gate in (*inner, *outer):
        if len({gate.left, gate.right} & owners) == 1:
            assert gate.antipodal
    replay = transport.Replay(sorted(owners), [g for g in inner if {g.left, g.right} <= owners])
    banks, clicks, waiting = replay.run()
    home = replay.index[center]
    history = observer["history"][:CUT]
    np.testing.assert_array_equal(banks[:CUT, home], [event["sign_banks"] for event in history])
    np.testing.assert_array_equal(
        clicks[:CUT, home], [[event["click_word_A"], event["click_word_B"]] for event in history],
    )
    counts = transport.clock_counts(banks[:CUT, home])
    visits = counts[-1] @ transport.CLOCK_WEIGHTS
    reference_visits = clock["clock_port_reference_visits_by_sweep"][CUT - 1]
    np.testing.assert_allclose(visits, reference_visits, atol=1e-8, rtol=0)

    assert [core[owner] for owner, _ in path] == [2, 1, 1, 1, 0]
    # The intermediate owner has no direct seam between its two gateway ports.
    assert tuple(sorted((PATH[1][1], PATH[-2][1]))) not in transport.law.LABELLING
    for (owner, p), (peer, q) in zip(path, path[1:]):
        if owner == peer:
            assert tuple(sorted((p, q))) in transport.law.LABELLING
        else:
            [gateway] = [g for g in inner if {g.left, g.right} == {owner, peer}]
            assert gateway.antipodal
            assert (p, q) == (gateway.port_at(owner), gateway.port_at(peer))
        np.testing.assert_allclose(
            transport.sim.rotation(p, q, 0), np.eye(6), rtol=0, atol=TOLERANCE,
        )
    stocks = np.array([waiting[CUT - 1, replay.index[owner], p] for owner, p in path[1:]])
    np.testing.assert_allclose(stocks[:, 3:], 0, atol=TOLERANCE, rtol=0)
    np.testing.assert_allclose(stocks.imag, 0, atol=TOLERANCE, rtol=0)
    np.testing.assert_allclose(np.linalg.norm(stocks, axis=1), 1, atol=TOLERANCE, rtol=0)
    original_words = transport.sim.source_words(transport.LEVEL, [owner for owner, _ in path], "native")
    original_sectors = [int(word) >> p & 1 for word, (_, p) in zip(original_words, path)]
    assert original_sectors == [1, 0, 0, 0, 0]
    return center, stocks, {
        "topology_digest": origin["topology_digest"],
        "protocol_sha256": source_hash,
        "center_records_sha256": hashes["center.records.json"],
        "center_clock_sha256": hashes["center.clock.json"],
        "center_absolute_reference_visits_at_start": reference_visits,
        "start_sweep_before_gateways": CUT,
        "baseline_replay_owner_offsets": sorted(owner - center for owner in owners),
        "center_comparison_banks_matched_through_start_sweep": CUT * 33,
        "center_detector_bits_matched_through_start_sweep": CUT * 24,
        "original_path_sectors": original_sectors,
    }


def comparison(input_ray, host, ordinary=False):
    """Keep the joint plus sign, waiting host at source and perpendicular receiver."""
    incoming = np.outer(input_ray, host)
    positive = (incoming + incoming.T) / 2
    # Separate delivery records the same sign odds and leaves the two stocks in place.
    receiver_input = host.conj() @ (incoming if ordinary else positive)
    accepted = receiver_input - host * np.vdot(host, receiver_input)
    if not ordinary:
        linear = (input_ray - host * np.vdot(host, input_ray)) / 2
        np.testing.assert_allclose(accepted, linear, atol=TOLERANCE, rtol=0)
    weight_in = float(np.vdot(incoming, incoming).real)
    weight_plus = float(np.vdot(positive, positive).real)
    weight_out = float(np.vdot(accepted, accepted).real)
    return accepted, {
        "minus_stopped": round(max(0.0, weight_in - weight_plus), 15),
        "plus_refused": round(max(0.0, weight_plus - weight_out), 15),
        "admitted": round(weight_out, 15),
    }


def read_tag(launch, hosts, analyzers, ordinary_last=False):
    ledger = []
    reads = {}
    ray = launch
    for step, host in enumerate(hosts, start=1):
        ray, counts = comparison(ray, host, ordinary=ordinary_last and step == STOPS[-1])
        ledger.append(counts)
        if step in STOPS:
            bright = float(abs(np.vdot(analyzers[step], ray)) ** 2)
            admitted = float(np.vdot(ray, ray).real)
            reads[str(step)] = {
                "bright_per_start": round(bright, 15),
                "complement_per_start": round(max(0.0, admitted - bright), 15),
                "bright_given_admitted": round(bright / admitted, 12) if admitted > TOLERANCE else None,
            }
    total = sum(x["minus_stopped"] + x["plus_refused"] for x in ledger) + ledger[-1]["admitted"]
    np.testing.assert_allclose(total, 1.0, atol=TOLERANCE, rtol=0)
    return {"all_appointments": ledger, "terminal_analyzers": reads}


def optical_reads(stocks):
    hosts = [normalized(host) for host in stocks[:, :3].real]
    basis = []
    for coordinate in np.eye(3):
        ray = coordinate - hosts[0] * np.dot(hosts[0], coordinate)
        for reference in basis:
            ray -= reference * np.dot(reference, ray)
        if np.linalg.norm(ray) > TOLERANCE:
            basis.append(normalized(ray))
    first_axis, second_axis = basis
    launch_positive = normalized(first_axis + second_axis)
    launch_negative = normalized(first_axis - second_axis)

    # The calibration uses a separately prepared positive reference and the
    # constituent single-receiver projections instead of joint contractions.
    projected = np.column_stack(basis)
    analyzers = {}
    gains = {}
    for step, host in enumerate(hosts, start=1):
        projected = (np.eye(3) - np.outer(host, host)) @ projected / 2
        if step in STOPS:
            analyzers[step] = normalized(projected @ normalized(np.ones(2)))
            gains[str(step)] = np.linalg.svd(projected, compute_uv=False).round(14).tolist()
    result = {
        "positive_phase": read_tag(launch_positive, hosts, analyzers),
        "negative_phase": read_tag(launch_negative, hosts, analyzers),
        "incoherent_basis_arms": [read_tag(axis, hosts, analyzers) for axis in (first_axis, second_axis)],
        "aligned_no_launch": read_tag(hosts[0], hosts, analyzers),
        "last_gateway_ordinary_delivery": read_tag(
            launch_positive, hosts, analyzers, ordinary_last=True,
        ),
    }
    for step in STOPS:
        positive = result["positive_phase"]["terminal_analyzers"][str(step)]["bright_given_admitted"]
        negative = result["negative_phase"]["terminal_analyzers"][str(step)]["bright_given_admitted"]
        assert positive is not None and negative is not None
        assert abs(positive - negative) > TOLERANCE
    assert result["aligned_no_launch"]["all_appointments"][0]["admitted"] == 0
    assert result["last_gateway_ordinary_delivery"]["all_appointments"][-1]["admitted"] == 0
    for choice, reference in zip(
        result["last_gateway_ordinary_delivery"]["all_appointments"][:-1],
        result["positive_phase"]["all_appointments"][:-1],
    ):
        assert choice == reference
    return result, gains


def section_geometry(center):
    data = json.loads((geometry.HERE / "inputs.json").read_bytes())
    geometry.verify_inputs(data)
    sphere = geometry.Sphere(data)
    section_points = [sphere.center(202, center + PATH[step][0]) for step in STOPS]
    for point in section_points:
        lo, hi = geometry.norm(point)
        assert lo <= geometry.S <= hi
    assert geometry.norm(geometry.sub(*section_points))[0] > 0
    return {
        "distinct_angular_owners": True,
        "both_assigned_to_the_same_carrier_radius": True,
        "calibrated_transverse_sizes": [None, None],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    center, stocks, source = background(args.archive, args.protocol)
    reads, gains = optical_reads(stocks)
    result = {
        "source": source,
        "probe_path_owner_offsets_and_ports": PATH,
        "terminal_appointments": STOPS,
        "phase_and_refusal_records": reads,
        "amplitude_gains_in_two_calibrated_launch_directions": gains,
        "section_geometry": section_geometry(center),
    }
    out = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(out)
    elif RECEIPT.read_text() != out:
        raise SystemExit("Two-receiver replay differs from its receipt")
    for arm in ("positive_phase", "negative_phase", "last_gateway_ordinary_delivery"):
        print(arm, result["phase_and_refusal_records"][arm]["terminal_analyzers"])


if __name__ == "__main__":
    main()
