"""Bound a constant comoving expansion rate from repeated two-way returns on one central hand."""
import argparse
from bisect import bisect_right
from functools import cache
from hashlib import sha256
import json
import math
from pathlib import Path
import struct
import zlib

import numpy as np

from .... import RELEASE
from ....clocks.audit import SWING
from ....runs.verify_slice_journal import digest, require
from ...row_30.cross_level import enrolled_graph
from ..beacon_observation.measure import COPIES, STOP, hand, local_readings, transfers
from ..read_beacon_evidence import unwrap_clicks

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
STUDY = LAW / "cosmology"
SEED13 = 2026120428


def registered(archive, manifest, name):
    data = (archive/name).read_bytes()
    record = manifest["files"][name]
    require(len(data) == record["bytes"] and sha256(data).hexdigest() == record["sha256"], "File differs: "+name)
    return data


def sphere_prefix(archive, manifest):
    stem = "api/level13/band-00000"
    meta = json.loads(registered(archive, manifest, stem+".json"))
    index = registered(archive, manifest, stem+".idx")
    entries = registered(archive, manifest, stem+".bin")
    measured = {}
    for version in range(STOP+1):
        lo, hi = meta["offsets"][version:version+2]
        total = 0
        for offset, size, count in struct.iter_unpack("<QII", index[16*lo:16*hi]):
            block = zlib.decompress(entries[offset:offset+size])
            require(len(block) == 5*count, "Damaged compressed band")
            keys = np.cumsum(np.frombuffer(block[:4*count], dtype="<u4"), dtype="<u8")
            for key, value in zip(keys.tolist(), block[4*count:], strict=True):
                require(key not in measured, "Repeated origin")
                measured[key] = (version, *divmod(value, 4))
            total += count
        require(total == meta["counts"][version], "Incomplete version")
    return measured


def read_sphere(archive, manifest):
    n = manifest["owners"]
    root = archive/"level13/material"
    graph = np.memmap(root/"neighbors.u32", mode="r", dtype="<u4", shape=(n, 3))
    material = np.memmap(root/"rows.u8", mode="r", dtype="u1", shape=(n, 48))
    used = {}

    @cache
    def row(owner):
        peers, record = list(map(int, graph[owner])), bytes(material[owner])
        used[owner] = struct.pack("<Q3I", owner, *peers)+record
        return peers, record

    enrolled = enrolled_graph(row)
    home = 0
    center = local_readings(home, row, enrolled)
    require(sphere_prefix(archive, manifest) == center, "Level 13 central receipts differ from registered query band")
    rng = np.random.default_rng(SEED13)
    arms = [hand(rng, duty) for duty in (1, 2)]
    launches = arms[0]["marks"]
    remote_hand = hand(rng, 1)
    remote_marks = []
    routes = []
    for slot, beacon in sorted(enrolled(home).items()):
        remote = local_readings(beacon, row, enrolled)
        incoming, received = transfers(center, remote, slot)
        outgoing, supplied = transfers(remote, center, row(beacon)[0].index(home))
        if slot == 0:
            for emitted in remote_hand["marks"]:
                pos = bisect_right(incoming, emitted)
                if pos < len(incoming):
                    remote_marks.append([emitted, incoming[pos]])
        transcript = []
        for launch in launches:
            nxt = bisect_right(outgoing, launch)
            accepted = outgoing[nxt] if nxt < len(outgoing) else None
            ret = bisect_right(incoming, accepted) if accepted is not None else len(incoming)
            returned = incoming[ret] if ret < len(incoming) else None
            transcript.append([launch, accepted, returned])
        routes.append({"slot": slot, "beacon": str(beacon), "incoming_native_facts": received,
                       "outgoing_native_facts": supplied, "challenges": transcript})
    return {"receiver": str(home), "clock_seed": SEED13,
            "measured_prefix_origins": len(center), "cached_material_rows": len(used),
            "material_extract_sha256": sha256(b"".join(used[k] for k in sorted(used))).hexdigest(),
            "material_hash_scope": "The complete registered query band and manifest were hashed. The native record checksum covers the sampled row and neighbour bytes, in increasing address order.",
            "routes": routes, "hand_clicks": [arm["clicks"] for arm in arms],
            "remote_hand_clicks": remote_hand["clicks"], "remote_and_receiving_crest_versions": remote_marks}


def read_slice(manifest):
    source = STUDY/"beacon-clock-audit.json"
    clock = json.loads(source.read_bytes())
    archive = clock["archive"]
    require(archive["journal_sha256"] == manifest["files"][manifest["journal"]]["sha256"], "Wrong central journal")
    for filename, checksum in archive["material_sha256"].items():
        require(manifest["files"][f"level202-r3000/material/{filename}"]["sha256"] == checksum, "Wrong material origin")
    receiver = clock["receiver_key_offset"]
    base = int(clock["receiver_address"])-receiver
    instrument = clock["passive_instrument"]
    require(instrument["independent_copies_per_quadrature"] == COPIES and instrument["last_tested_version"] == STOP,
            "Clock detector differs")
    panels = {p["pulses_per_commit"]: p["clicks"] for p in instrument["clock_panels"] if p["key_offset"] == receiver}
    routes = []
    for seam in clock["direct_seams"]:
        tags = seam["central_challenges"]
        routes.append({"slot": seam["central_native_slot"], "beacon": str(base+seam["source_key_offset"]),
                       "incoming_native_facts": seam["confirmed_facts_source_to_center"],
                       "outgoing_native_facts": seam["confirmed_facts_center_to_source"],
                       "challenges": [[p["launch"], p["source_read"], p["central_return"]] for p in tags]})
    selected, = [seam for seam in clock["direct_seams"] if seam["central_native_slot"] == 0]
    remote, = [p for p in instrument["clock_panels"] if p["key_offset"] == selected["source_key_offset"]]
    marks = [[r["emission_version"], r["receiving_version"]] for r in selected["identities"]]
    return {"receiver": clock["receiver_address"], "measured_prefix_origins": archive["central_receipts_through_test_window"],
            "clock_receipt_sha256": digest(source), "clock_seed": instrument["seed"],
            "routes": routes, "hand_clicks": [panels[k] for k in (1, 2)],
            "remote_hand_clicks": remote["clicks"], "remote_and_receiving_crest_versions": marks}


def log_flight(start, stop, h):
    """The logarithm of integral exp(-h t)dt on [start,stop], for nonnegative h."""
    width = stop-start
    if h == 0:
        return math.log(width)
    return -h*start+math.log(-math.expm1(-h*width)/h)


def crossing(early, late):
    """Find where their comoving integrals are equal. The ratio increases for disjoint ordered windows."""
    def difference(h):
        return log_flight(*early, h)-log_flight(*late, h)
    if difference(0) >= 0:
        return 0.
    lower, upper = 0., 1.
    while difference(upper) < 0:
        upper *= 2
    for _ in range(65):
        mid = (lower+upper)/2
        if difference(mid) < 0:
            lower = mid
        else:
            upper = mid
    return (lower+upper)/2


def rate_interval(stamps, error):
    """All echoes must admit the same comoving range within their timestamp boxes."""
    inner = [(s+error, r-error) for s, r in stamps]
    outer = [(s-error, r+error) for s, r in stamps]
    require(all(s < r for s, r in inner), "Unresolved return duration")
    require(all(a[1] < b[0] for a, b in zip(outer, outer[1:])), "Overlapping clock windows")
    lower, upper = 0., math.inf
    upper_pair = None
    for j in range(1, len(stamps)):
        for i in range(j):
            flat_difference = log_flight(*inner[i], 0)-log_flight(*outer[j], 0)
            if flat_difference > 0:
                return None
            hi = crossing(inner[i], outer[j])
            lo = crossing(outer[i], inner[j])
            lower = max(lower, lo)
            if hi < upper:
                upper, upper_pair = hi, [i+1, j+1]
    if lower > upper:
        return None
    return {"nonnegative_h_per_clock_radian": [lower, upper], "upper_limiting_echoes": upper_pair,
            "h_times_first_to_last_launch_upper": upper*(stamps[-1][0]-stamps[0][0]+2*error)}


def controls(stamps, error):
    """Exercise the inference on analytic expanding light flight and a changing turnaround on a static link."""
    launches = [s-stamps[0][0] for s, _ in stamps]
    width = stamps[0][1]-stamps[0][0]
    h = 0.01
    flight = -math.expm1(-h*width)/h
    widths = [-math.log1p(-h*flight*math.exp(h*s))/h for s in launches]
    generated = [(s, s+w) for s, w in zip(launches, widths, strict=True)]
    limits = rate_interval(generated, error)
    require(limits is not None and 0 < limits["nonnegative_h_per_clock_radian"][0] < h <
            limits["nonnegative_h_per_clock_radian"][1], "Expanding-prompt control failed")
    waits = [0. if i == 0 else w-width for i, w in enumerate(widths)]
    require(min(waits) >= -1e-12 and all(abs(s+width+wait-r) < 1e-12 for (s,r), wait in zip(generated, waits)),
            "Static delayed-return counterexample failed")
    return {"input_h_per_radian": h, "recovered": limits, "flat_static_link_round_trip": width,
            "added_reflector_waits_reproducing_all_expanding_returns": waits}


def aligned_receiver(record, central, stamps, error):
    """Infer the signed rapidity gain on a constant-acceleration, longitudinal rigid beacon interpretation."""
    marks = record["remote_and_receiving_crest_versions"]
    remote = unwrap_clicks(record["remote_hand_clicks"], COPIES)
    require(len(marks) == 7, "Missing remote crests")
    emitted = remote[marks[-1][0]]-remote[marks[0][0]]
    received = central[marks[-1][1]]-central[marks[0][1]]
    delta = 2*error
    q = [(emitted-delta)/(received+delta), (emitted+delta)/(received-delta)]
    widths = [r-s for s,r in stamps]
    duration = [max(widths)-delta, min(widths)+delta]
    require(0 < duration[0] <= duration[1] and q[0] > 0, "No common rigid-link reading")
    span = stamps[-1][0]-stamps[0][0]
    gains = [2*math.log(lapse)*elapsed/flight for lapse in q for elapsed in (span-delta,span+delta) for flight in duration]
    # With c=1, transverse worldlines of equal constant acceleration g lie on
    # equal hyperbolae separated by Y; null propagation takes D/2 on each leg.
    D = sum(duration)/2
    transverse = []
    for g in (0., .05, 1.):
        Y = D/2 if g == 0 else 2*math.sinh(g*D/4)/g
        recovered = 2*Y if g == 0 else 4*math.asinh(g*Y/2)/g
        require(abs(recovered-D) < 1e-12, "Transverse clock/echo control failed")
        transverse.append({"g_over_c_in_inverse_central_phase_units": g, "transverse_separation_in_c_units": Y,
                           "recovered_echo_duration": recovered, "remote_to_central_proper_rate": 1})
    return {"slot": 0, "crest_count": len(marks), "equal_gain_proper_period_ratio": q,
            "common_echo_duration_phase_bounds": duration, "signed_g_parallel_times_launch_span_over_c": [min(gains),max(gains)],
            "transverse_beacon_controls_in_clock_phase_units": transverse}


def measure(archive):
    catalogue = json.loads((archive/"catalogue.json").read_bytes())
    provenance = json.loads((STUDY/"provenance.json").read_bytes())
    require(catalogue["release"] == provenance["release"] == RELEASE, "Release differs")
    # One simultaneous 99% envelope for four central and two remote panels at all appointments.
    frequencies = 6*(STOP+1)*2
    f_error = math.sqrt(math.log(2*frequencies/.01)/(2*COPIES))
    error = math.asin(math.sqrt(2)*f_error/SWING)
    records = {}
    for name, reader in [("level13", read_sphere), ("level202-r3000", read_slice)]:
        reference = catalogue["runs"][name]
        path = archive/reference["manifest"]
        require(digest(path) == reference["manifest_sha256"], "Manifest mismatch")
        manifest = json.loads(path.read_bytes())
        require(manifest["release"] == RELEASE and manifest["native_kernel_sha256"] == provenance["native_kernel_sha256"]
                and manifest["electric_kernel_sha256"] == provenance["electric_kernel_sha256"]
                and manifest["electric_sha256"] == provenance["runs"][name]["electric_sha256"], "Wrong flux law")
        record = reader(archive, manifest) if name == "level13" else reader(manifest)
        record.update(manifest_sha256=digest(path), electric_sha256=manifest["electric_sha256"])
        selected, = [s for s in record["routes"] if s["slot"] == 0]
        require(all(r is not None for _, _, r in selected["challenges"]), "Slot-zero echo censored")
        arms = []
        for duty, clicks in enumerate(record["hand_clicks"], 1):
            angle = unwrap_clicks(clicks, COPIES)
            stamps = [(angle[l], angle[r]) for l, _, r in selected["challenges"]]
            limits = rate_interval(stamps, error)
            require(limits is not None and limits["nonnegative_h_per_clock_radian"][0] == 0, "Static flight rejected")
            bound = limits["h_times_first_to_last_launch_upper"]
            arms.append({"pulses_per_appointment": duty, "flight_durations_radians": [r-s for s,r in stamps],
                         "first_to_last_launch_phase_radians": stamps[-1][0]-stamps[0][0],
                         "expanding_vacuum_branch": limits, "relative_scale_growth_upper": math.expm1(bound),
                         "normalized_relative_acceleration_times_span_squared_upper": bound*bound})
            if duty == 1:
                record["analytic_control"] = controls(stamps, error)
                record["aligned_receiver_acceleration_branch"] = aligned_receiver(record, angle, stamps, error)
        record["phase_reductions"] = arms
        records[name] = record
    return {"release": RELEASE, "preselected_gateway": 0, "joint_confidence": .99, "clock_trials_per_quadrature": COPIES,
            "phase_error_radians": error, "frequency_count": frequencies, "runs": records,
            "physical_inputs": "The same freely comoving beacon reflects immediately, both legs follow radial null propagation in an expanding flat de Sitter chart, and the central hand advances proportionally to its comoving proper time with a stable gain. Effective seconds per radian are needed for SI units. The passive tags were copied on productive comparisons and the hand duty was selected by the instrument."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(measure(args.archive), indent=2, ensure_ascii=False)+"\n")
