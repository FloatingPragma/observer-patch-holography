"""Reconstruct the complete earlier contacts of two archived births and read their owners' records."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct
from urllib.request import Request, urlopen

from .inference import measure
from .....runs.read_selected import packed_blocks


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
DEPOSIT = LAW / "runs/level202-r3000"
CAMERA_SHA = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
PROJECTION_SHA = "29b65464e55e0f2d1d5ec560063e204b7a84b38fab2d31c978b44aa4b80eecd8"
MANIFEST_SHA = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
MATERIAL_SHA = "ac7fd5a465c7db7dba96cd9bba65faa86b1dd4cee0568c6dfcdf692f71af6317"
JOURNAL_SHA = "678481eca82ea952d3d9fc9c170af75d252f8dd8d711c2205dca4f3813f22318"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r3000"
PUBLIC = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/{RUN}/"
ORIGINAL = ((1597173462, 1597173463), (1597173417, 1597173422))
COFACIAL = ((1597173373, 1597173375), (1597173369, 1597173374))
SHARED_GUARD = ((1597173349, 1597173351), (1597173354, 1597173365))
SHARED_GUARD_SCHEDULE = (
    (1597173349, 1597173370), (1597173349, 1597173357),
    (1597173349, 1597173351), (1597173354, 1597173357), (1597173354, 1597173365),
)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


class OutsideCamera(ValueError):
    """A necessary earlier encounter is not available on both ends."""


def history(rows, births):
    """Trace every earlier enrolled service of either endpoint recursively."""
    events = {}

    def visit(edge):
        if edge in events:
            return
        a, b = edge
        ra, rb = rows[a], rows[b]
        sa = ra["peers"].index(b)
        sb = ra["back"][sa]
        require(rb["peers"][sb] == a and rb["back"][sb] == sa, "Asymmetric recorded gateway")
        x, y = ra["words"][sa], rb["words"][sb]
        rank = ra["ranks"][sa]
        require(rank == rb["ranks"][sb] > 0 and x >> 4 == y >> 4 in (0, 1)
                and (x & 3, (x >> 2) & 3) == ((y >> 2) & 3, y & 3), "Inconsistent reciprocal receipt")
        events[edge] = (rank, x)
        for owner in edge:
            row = rows[owner]
            require(len({r for r in row["ranks"] if r}) == sum(bool(r) for r in row["ranks"]),
                    "Two operations share an owner's rank")
            for peer, prior, word in zip(row["peers"], row["ranks"], row["words"], strict=True):
                require((prior == 0) == (word >> 4 == 3), "Unclassified enrollment")
                if 0 < prior < rank:
                    if peer not in rows:
                        raise OutsideCamera("Earlier contact leaves camera")
                    visit(tuple(sorted((owner, peer))))

    for edge in births:
        visit(edge)
    return events


def common_guard(events, births):
    """Recognize the two birth signs compared with one common, unreported earlier owner."""
    endpoint = {owner: (index, side) for index, edge in enumerate(births)
                for side, owner in enumerate(edge)}
    guarded = defaultdict(list)
    for edge, (rank, _) in events.items():
        if edge in births:
            continue
        attached = endpoint.keys() & edge
        if len(attached) != 1:
            return None
        owner, = attached
        index, side = endpoint[owner]
        if rank >= events[births[index]][0]:
            return None
        other, = set(edge) - attached
        guarded[other].append((index, side))
    repeated = [(owner, sorted(ends)) for owner, ends in guarded.items() if len(ends) > 1]
    if len(repeated) != 1:
        return None
    owner, ends = repeated[0]
    if [index for index, side in ends] != [0, 1]:
        return None
    return owner, [side for index, side in ends], len(guarded) - 1


def find_apertures(rows):
    births = sorted((a, b) for a, row in rows.items()
                    for b, w in zip(row["peers"], row["words"], strict=True)
                    if b in rows and a < b and w >> 4 == 1)
    cones = {}
    for edge in births:
        try:
            cones[edge] = history(rows, (edge,))
        except OutsideCamera:
            continue
    owners = {e: {a for pair in g for a in pair} for e, g in cones.items()}
    shared = []
    for e, f in combinations(cones, 2):
        if owners[e].isdisjoint(owners[f]):
            continue
        if common_guard(cones[e] | cones[f], (e, f)):
            shared.append((e, f))
    shared.sort(key=lambda pair: (max(rows[a]["ring"] for edge in pair for a in edge), pair))
    return {"two_ended_births": len(births), "complete_single_birth_histories": len(cones),
            "shared_guard_birth_pairs": shared}


def read_camera(path):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == CAMERA_SHA, "Different Level 202 camera")
    camera = json.loads(raw)
    require((camera["run"], camera["release"], camera["material_sha256"]) == (RUN, RELEASE, MATERIAL_SHA),
            "Camera preparation changed")
    return {r[0]: dict(ring=r[1], index=r[2], peers=r[4], back=r[5], words=r[6], ranks=r[7], flux=r[8][:3])
            for r in camera["nodes"]}


def journal_readings(owners):
    receipt = json.loads((DEPOSIT / "level202-central.json").read_bytes())
    journal = DEPOSIT / receipt["journal"]
    require(sha256(journal.read_bytes()).hexdigest() == receipt["journal_file_sha256"] == JOURNAL_SHA,
            "Different observer journal")
    home = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    require(home == 1597151118, "Unexpected central observer")
    found = {}
    for keys, versions, kinds in packed_blocks(journal, receipt["origin_count"]):
        for owner in owners - found.keys():
            if not int(keys[0]) <= owner <= int(keys[-1]):
                continue
            i = int(keys.searchsorted(owner))
            if int(keys[i]) == owner:
                slot, load = divmod(int(kinds[i]), 4)
                found[owner] = [int(versions[i]), slot, load]
        if len(found) == len(owners):
            break
    require(found.keys() == owners, "Missing source opening in observer 0's journal")
    return dict(sorted(found.items()))


def analyze(rows, births, journal):
    events = history(rows, births)
    schedule = sorted(events, key=lambda e: (events[e][0], e))
    indices = [schedule.index(edge) for edge in births]
    owners = {a for edge in schedule for a in edge}
    live = {a: journal[a][2] for a in owners}
    strict = []
    for a, b in schedule:
        _, word = events[a, b]
        fires = abs(live[a] - live[b]) == 2
        require((live[a], live[b], int(fires)) == (word & 3, word >> 2 & 3, word >> 4),
                "Forward repair disagrees with archived endpoint readings")
        strict.append(fires)
        if fires:
            live[a] = live[b] = 1
    require(all(strict[i] for i in indices), "Selected endpoint lacks a birth")
    current = []
    for a, b in births:
        left = rows[a]["flux"][rows[a]["peers"].index(b)]
        right = rows[b]["flux"][rows[b]["peers"].index(a)]
        require(left == -right and left in (0, 3 if events[a, b][1] & 3 == 2 else -3),
                "Birth electric transfers disagree")
        current.append(left)
    law = measure(schedule, indices)
    weights = law["weights"]
    retained = sum(weights)
    result = {
        "births": births, "birth_indices": indices, "schedule": schedule,
        "service_ranks": [events[e][0] for e in schedule], "archived_strict_guards": strict,
        "archived_left_double_bits": [int((events[e][1] & 3) == 2) for e in births],
        "archived_left_electric_thirds": current,
        "complete_history_owner_count": len(owners), "unreported_guards_summed": law,
        "two_birth_probability": str(Fraction(retained, law["denominator"])),
        "conditional_word_probabilities": [str(Fraction(w, retained)) for w in weights],
        "conditional_lexical_agreement": str(Fraction(weights[0] + weights[3], retained)),
    }
    bridge = common_guard(events, births)
    if bridge:
        owner, sides, private = bridge
        # A forced extreme cannot already have undergone a strict service. Every
        # prior external guard must avoid its opposing extreme, even when unread.
        by_load = []
        for load, prior in enumerate((1, 5, 1)):
            arm = []
            for word in ((0, 0), (0, 1), (1, 0), (1, 1)):
                seen = [2 * (bit ^ side) for bit, side in zip(word, sides, strict=True)]
                arm.append(prior * 6**private * int(all(abs(x - load) != 2 for x in seen)))
            by_load.append(arm)
        require([sum(col) for col in zip(*by_load)] == weights, "Independent shared-owner count differs")
        result["shared_owner"] = {"owner": owner, "endpoint_sides": sides, "private_guard_owners": private,
                                  "joint_weights_by_observed_opening_load_0_1_2": by_load}
    return result


def verify_public_ranges(rows):
    """Independently check the bounded address and primary rows at their original offsets."""
    with urlopen(PUBLIC + "manifest.json", timeout=30) as reply:
        raw = reply.read()
    require(sha256(raw).hexdigest() == MANIFEST_SHA, "Wrong public manifest")
    manifest = json.loads(raw)
    require(manifest["files"][RUN + "/material/rows.u8"]["sha256"] == MATERIAL_SHA
            and manifest["files"][manifest["journal"]]["sha256"] == JOURNAL_SHA, "Changed material or journal")
    lo, hi = min(r["index"] for r in rows.values()), max(r["index"] for r in rows.values())
    require(hi - lo < 10000, "Range exceeds the registered camera aperture")
    for filename, width in (("keys.u64", 8), ("rows.u8", 48), ("core-mask.u8", 1),
                            ("reverse.u8", 3), ("neighbors.u32", 12), ("electric.i8", 8)):
        start, stop = width * lo, width * (hi + 1) - 1
        request = Request(PUBLIC + "material/" + filename, headers={"Range": f"bytes={start}-{stop}"})
        with urlopen(request, timeout=30) as reply:
            extent = manifest["files"][RUN + "/material/" + filename]["bytes"]
            require(reply.status == 206 and reply.headers["Content-Range"] == f"bytes {start}-{stop}/{extent}",
                    "Wrong public range")
            data = reply.read(stop - start + 2)
        require(len(data) == stop - start + 1, "Incomplete public range")
        for owner, row in rows.items():
            begin = width * (row["index"] - lo)
            part = data[begin:begin + width]
            if filename == "keys.u64":
                require(int.from_bytes(part, "little") == owner, "Wrong native address")
            elif filename == "rows.u8":
                require(list(part[4:7]) == row["words"] and list(struct.unpack_from("<3H", part, 8)) == row["ranks"],
                        "Gateway or rank differs from public primary")
            elif filename == "reverse.u8":
                require(list(part) == row["back"], "Reverse slots differ from public material")
            elif filename == "electric.i8":
                require(list(struct.unpack_from("<3b", part)) == row["flux"], "Different electric transfers")
            elif filename == "neighbors.u32":
                for slot, peer_index in enumerate(struct.unpack("<3I", part)):
                    peer = row["peers"][slot]
                    if peer in rows:
                        require(rows[peer]["index"] == peer_index, "Public gateway has a different peer")
            else:
                require(part == b"\x01", "Owner outside reporting core")


def reproduce(path=None, public=False):
    if path:
        rows = read_camera(path)
        census = find_apertures(rows)
    else:
        saved = json.loads((HERE / "camera.json").read_bytes())
        rows = {int(a): r for a, r in saved["source_rows"].items()}
        census = saved["camera_census"]
    bridges = [tuple(tuple(edge) for edge in pair) for pair in census["shared_guard_birth_pairs"]]
    require(bridges and bridges[0] == SHARED_GUARD, "Shared guard selection changed")
    apertures = [ORIGINAL, COFACIAL, *bridges]
    owners = {a for births in apertures for edge in history(rows, births) for a in edge}
    rows = {a: rows[a] for a in sorted(owners)}
    # Pin the complete source selection obtained from the authenticated full camera.
    # The compact replay can check its census only against this commitment.
    projection = {"camera_census": census, "source_rows": {str(a): r for a, r in rows.items()}}
    wire = json.dumps(projection, sort_keys=True, separators=(",", ":")).encode()
    require(sha256(wire).hexdigest() == PROJECTION_SHA, "Different camera census or source-row projection")
    if public:
        verify_public_ranges(rows)
    journal = journal_readings(owners)
    results = [analyze(rows, births, journal) for births in apertures]
    require(tuple(results[2]["schedule"]) == SHARED_GUARD_SCHEDULE, "Near guard schedule changed")
    return {"release": RELEASE, "run": RUN, "manifest_sha256": MANIFEST_SHA, "camera_sha256": CAMERA_SHA,
            "material_sha256": MATERIAL_SHA, "observer0_journal_sha256": JOURNAL_SHA,
            "observer0_address_offset": 1597151118, "camera_census": census, "source_rows": rows,
            "observer0_version_slot_opening": journal, "apertures": results}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--camera", type=Path, help="published face.json to repeat the complete selection")
    cli.add_argument("--public-ranges", action="store_true", help="check the original public material bytes")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(reproduce(args.camera, args.public_ranges), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "camera.json").read_text(), "Different camera receipt")
        if args.camera:
            print("Recomputed the whole-camera census and verified the projected histories and observer 0's journal.")
        else:
            print("Verified the pinned camera projection and replayed the histories against observer 0's journal.")
    else:
        print(output, end="")
