"""Audit a reciprocal-tag boundary reader before interpreting its counts as proper areas."""
from collections import deque
from contextlib import ExitStack
from fractions import Fraction
from functools import cache
from hashlib import sha256
import argparse
import json
import math
import mmap
from pathlib import Path
import struct

MANIFESTS = {
    8: "9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce",
    10: "e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b",
    13: "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45",
}
CLOCK_STRETCH = {8: 2, 10: 8, 13: 64}
RELEASE = "20261203-electric-seams-v1"
HOME = 0
HERE = Path(__file__).resolve().parent
DEFAULT_ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam") / RELEASE / "observations"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def digest(data):
    return sha256(data).hexdigest()


def whole_sphere_frontiers(archive, level, *, multiples=(1, 2, 3)):
    run = f"level{level}"
    prefix = archive / run
    raw = (prefix / "manifest.json").read_bytes()
    require(digest(raw) == MANIFESTS[level], f"Unregistered manifest for {run}")
    manifest = json.loads(raw)
    require(manifest["release"] == RELEASE and manifest["run"] == run, "Wrong release or run")
    require(manifest["closure_certified"], "Need a completed small sphere")
    owners = manifest["owners"]
    require(owners == 20 * 4**level, "Wrong sphere census")
    receipt = (prefix / Path(manifest["receipt"]).name).read_bytes()
    require(digest(receipt) == manifest["files"][manifest["receipt"]]["sha256"], "Bad observer receipt")
    require(int(json.loads(receipt)["observer_native_address"]) == HOME, "Wrong receiving observer")
    require(multiples and all(type(i) is int and i > 0 for i in multiples)
            and tuple(sorted(set(multiples))) == tuple(multiples), "Invalid echo windows")
    times = [CLOCK_STRETCH[level] * i for i in multiples]
    with ExitStack() as stack:
        widths = {"neighbors.u32": 12, "reverse.u8": 3, "rows.u8": 48, "ports.u8": 3}
        arrays = {}
        for name, width in widths.items():
            path = prefix / "material" / name
            require(path.stat().st_size == owners * width, f"Wrong array extent: {path}")
            stream = stack.enter_context(path.open("rb"))
            arrays[name] = stack.enter_context(mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ))

        seen_rows = {}

        @cache
        def inputs(owner):
            require(0 <= owner < owners, "Invalid address")
            extract = {f: arrays[f][owner*w:(owner+1)*w] for f,w in widths.items()}
            peers = struct.unpack("<III", extract["neighbors.u32"])
            row = extract["rows.u8"]
            require(row[47] == 1 and len(set(peers)) == 3 and owner not in peers, "Bad owner record")
            require(len(set(extract["ports.u8"])) == 3 and all(p < 12 for p in extract["ports.u8"]),
                    "Invalid physical port labels")
            seen_rows[owner] = struct.pack("<I", owner) + b"".join(extract.values())
            return peers, extract["reverse.u8"], row

        @cache
        def links(owner, enrolled):
            peers, reverse, row = inputs(owner)
            result = []
            for slot, (other, back) in enumerate(zip(peers, reverse, strict=True)):
                other_peers, other_reverse, other_row = inputs(other)
                require(back < 3 and other_peers[back] == owner and other_reverse[back] == slot,
                        "Nonreciprocal physical port")
                if enrolled and not ((row[7] >> slot) & (other_row[7] >> back) & 1):
                    continue
                result.append(other)
            return result

        def archived_hand(owner, other=None):
            peers, back_slots, row = inputs(owner)
            if row[22] != 1:
                return None
            slot = row[23]
            require(slot < 3 and row[33] != 255, "Invalid terminal hand")
            if other is not None and peers[slot] != other:
                return None
            raw, corrected = struct.unpack_from("<HH", row, 40)
            require(raw != 65535 and corrected != 65535, "Incomplete terminal hand")
            peer_row = inputs(peers[slot])[2]
            copied = peer_row[37 + back_slots[slot]]
            held_stock = row[2] == 1
            column = 31 if held_stock else 35
            expected = (8 if held_stock else 16) | ((row[column] & 1) << 1) | (row[column+1] & 1)
            require(copied == expected, "Booked peer lacks the same two detector outcomes")
            return {"observer": owner, "booked_peer": peers[slot],
                    "raw_exposure_word": raw, "corrected_exposure_word": corrected,
                    "peer_detector_copy": copied}

        def replay(enrolled):
            # A commissioned immediate echo on an enrolled link, with one
            # appointment per crossing and no inferred physical clock.
            distance = {HOME: 0}
            pending = deque([HOME])
            while pending:
                owner = pending.popleft()
                k = distance[owner]
                if k == times[-1] + 1:
                    continue
                for other in links(owner, enrolled):
                    if other not in distance:
                        pending.append(other)
                        distance[other] = k + 1
            records = []
            for k in times:
                cut = sorted((owner, other) for owner, rank in distance.items() if rank == k
                             for other in links(owner, enrolled) if distance[other] == k+1)
                require(cut, "Boundary must be nonempty")
                booked = [(a,b) for a,b in cut if archived_hand(a,b) or archived_hand(b,a)]
                records.append({
                    "receiver_round_trip_appointments": 2*k,
                    "outward_boundary_links": len(cut),
                    "crossing_links_with_a_booked_terminal_hand_on_the_same_link": len(booked),
                    "boundary_links_sha256": digest(b"".join(struct.pack("<II", *edge) for edge in cut)),
                    "owners_who_can_return": sum(v <= k for v in distance.values()),
                })
            first_bookings = []
            for owner in sorted(distance,key=lambda x:(distance[x],x)):
                hand = archived_hand(owner)
                if hand:
                    first_bookings.append(hand | {"enrolled_route_crossings":distance[owner]})
                    if len(first_bookings) == 3:
                        break
            return records, first_bookings

        commissioned, bookings = replay(True)
        permissive, _ = replay(False)
        row = inputs(HOME)[2]
        local_fields = {"status":row[22], "quadrature":row[33],
                        "exposure_words":list(struct.unpack_from("<HH",row,40))}
        return {
            "manifest_sha256": MANIFESTS[level], "receiver": HOME,
            "registered_screen_owners": owners,
            "archived_home_terminal_clock_fields": local_fields,
            "nearest_observers_with_archived_terminal_bookings": bookings,
            "sampled_reciprocal_records": len(seen_rows),
            "sampled_input_bytes_sha256": digest(b"".join(seen_rows[i] for i in sorted(seen_rows))),
            "enrolled_link_route": commissioned, "all_native_ports_control": permissive,
        }


def identify_shape(counts):
    """Use just the first two readings for the shape and hold out the third."""
    a, b, c = map(Fraction, counts)
    second, third = b/a, c/a
    record = {"ratios_to_first": [str(second), str(third)]}
    if not 1 < second < 4:
        return record | {"finite_positive_smooth_de_sitter_fit_to_first_two":False}
    t = 2/math.sqrt(second)-1
    predicted_third = ((3+t)/(1+3*t))**2
    # Evaluate the same constraint with exact fractions, avoiding rounding
    # deciding agreement between this discrete proxy and the branch.
    # Let z = sqrt(b/a). Then third = ((z+1)/(3-z))^2 and
    # q(3-z)^2=(z+1)^2 => (q-1)*z^2+9q-1=(6q+2)*z.
    implied_z = ((third-1)*second + 9*third - 1)/(6*third+2)
    fits = implied_z > 0 and implied_z**2 == second
    return record | {
        "finite_positive_smooth_de_sitter_fit_to_first_two":True,
        "cT_over_R_from_first_two": 2*math.atanh(math.sqrt(t)),
        "third_ratio_predicted_from_first_two":predicted_third,
        "held_third_matches_exactly":fits,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    runs = {level: whole_sphere_frontiers(args.archive, level) for level in MANIFESTS}
    arms = ("enrolled_link_route","all_native_ports_control")
    results = {}
    for arm in arms:
        reads = {level: identify_shape([r["outward_boundary_links"] for r in data[arm]])
                 for level, data in runs.items()}
        ratios = [Fraction(reads[level]["ratios_to_first"][0]) for level in MANIFESTS]
        results[arm] = {"level_shape_tests": reads,
                        "calibration_levels_8_and_10_give_one_scaled_clock_gain":ratios[0]==ratios[1],
                        "level_13_matches_level_8_ratio_at_scaled_window":ratios[0]==ratios[2],
                        "level_13_matches_level_10_ratio_at_scaled_window":ratios[1]==ratios[2]}
    # A known positive de Sitter profile has tanh(cT/2R)=1/3, with arbitrary
    # area unit. No discrete links or receipt versions were used to make it.
    control = identify_shape([1,Fraction(81,25),Fraction(49,9)])
    null = identify_shape([1,Fraction(81,25),Fraction(49,9)+Fraction(1,4)])
    require(control["held_third_matches_exactly"] and not null["held_third_matches_exactly"],
            "Test cannot distinguish known true and false inputs")
    report = {"release":RELEASE, "calibration_levels":[8,10], "held_level":13,
              "spacing_scale_assumed_for_test":"2**(L-8) in declared one-hop appointments; not a proper clock",
              "positive_de_sitter_detector_control":control, "shifted_third_waist_control":null,
              "frontier_tests":results,"runs":runs}
    out = json.dumps(report, indent=2) + "\n"
    if args.verify:
        require(out == (HERE/"three-level-frontier.json").read_text(), "Replay changed")
        print("Verified reciprocal boundaries and held-out area predictions on Levels 8, 10 and 13.")
    else:
        print(out,end="")


if __name__ == "__main__":
    main()
