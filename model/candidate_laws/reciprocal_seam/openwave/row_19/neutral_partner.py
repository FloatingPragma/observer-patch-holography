"""Check the native columns that hold the neutral single, then follow the neutral partner of every strict
birth on the Level 202 camera and in the whole run.

The kernel check carries the result: a native column that changed a pair with the neutral single stops
the replay. The archive is written by the same kernel. Its producer writes the settled charge as the
prepared table value plus the birth flux and a zero current for every quiet seam, so the passes over the
camera and the run check the custody of the archive and are no second reading.
"""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import LOADS
from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from ..row_04.quiet_selector import (
    BIRTH_TAG, CAMERA, CAMERA_SHA256, ELECTRIC, RANKS, RELEASE, RUN, RUN_SHA256,
    digest, fresh_meter, record_digest, require,
)


HERE = Path(__file__).resolve().parent
NEUTRAL_TAG = (1, 0)
ALPHABET = tuple(zip(LOADS, CHARGE_THIRDS, strict=True))


def selector_check():
    """Every native service of a pair that holds the neutral single, and the exchange control."""
    require([i for i, reading in enumerate(ALPHABET) if reading == NEUTRAL_TAG] == [4],
            "Charge-and-load detector no longer identifies one neutral native line")
    neutral = ALPHABET.index(NEUTRAL_TAG)
    counts = Counter()
    exchange_arms = {}
    labels = range(len(ALPHABET))
    # Thirteen ordered pairs hold the neutral single: the pair of two neutral singles counts once.
    for i, j in sorted({(neutral, peer) for peer in labels} | {(peer, neutral) for peer in labels}):
        for flux in (-3, 0, 3):
            terms = repair_terms(i, j, flux)
            require(len(terms) == 1 and terms[0].amplitude == 1
                    and (terms[0].left, terms[0].right, terms[0].flux) == (i, j, flux),
                    "A native service altered a pair that holds the neutral single")
            counts["native columns that hold the neutral single, with incoming flux"] += 1
    for peer, reading in enumerate(ALPHABET):
        swapped = swap_term(neutral, peer, 0)
        home, away = ALPHABET[swapped.left], ALPHABET[swapped.right]
        require(away == NEUTRAL_TAG and home == reading and swapped.flux == reading[1],
                "Exchange control lost the neutral single or its current")
        if reading == NEUTRAL_TAG:
            counts["exchange arms that leave the home reading unchanged"] += 1
        else:
            counts["exchange arms that change the home reading"] += 1
            exchange_arms[reading] = {"peer": reading, "native_home": NEUTRAL_TAG,
                                      "full_exchange_home": home,
                                      "full_exchange_current_thirds": swapped.flux}
    require(set(exchange_arms) == {(0, 0), (1, 1), BIRTH_TAG, (2, -3)},
            "Detector failed to tell an exchanged neutral home from a retained one")
    return {"counts": dict(counts),
            "exchange_arms_at_neutral_home": [exchange_arms[peer] for peer in sorted(exchange_arms)]}


def neutral_herald(meter, peer_reading):
    """The branch of a fresh matched meter in which the home holds the neutral partner."""
    result = {}
    for mode, rows in meter["both_heralds"].items():
        neutral = [row["final_owner_and_peer"] for row in rows if row["birth_charge_thirds"] == 0]
        expected = (NEUTRAL_TAG, peer_reading) if mode == "native" else (peer_reading, NEUTRAL_TAG)
        require(neutral == [expected], "Fresh meter disagrees on the neutral herald")
        result[mode] = {"home": expected[0], "peer": expected[1], "weight": "1/2"}
    return result


def camera_check(collider, run_directory):
    """Custody of the camera: settled pointers, birth records and the later contacts of each neutral partner."""
    camera_file = collider / "docs/LSS/data/player-electric" / f"{CAMERA}.json"
    manifest = run_directory / "manifest.json"
    require(digest(manifest) == RUN_SHA256 and digest(camera_file) == CAMERA_SHA256,
            "Unexpected archive or camera digest")
    package = json.loads(manifest.read_text())
    camera = json.loads(camera_file.read_text())
    names = ("rows.u8", "electric.i8")
    native_hashes = {name: package["files"][f"{RUN}/material/{name}"]["sha256"] for name in names}
    require(package["release"] == camera["release"] == RELEASE and package["run"] == camera["run"] == RUN,
            "Inconsistent release")
    require(all(digest(run_directory / "material" / name) == native_hashes[name] for name in names),
            "Native pointer arrays do not match the archive manifest")
    entries = camera["nodes"]
    nodes = {row[0]: row for row in entries}
    require(len(nodes) == len(entries), "Duplicate owner")

    with (run_directory / "material/rows.u8").open("rb") as material, \
         (run_directory / "material/electric.i8").open("rb") as electric:
        # Settled load and charge pointers. The producer derives the settled charge from the birth
        # record, so the comparison below checks custody.
        pointers = {}
        for who, _, ix, *_ in sorted(entries, key=lambda row: row[2]):
            material.seek(48 * ix + 1)
            electric.seek(8 * ix + 6)
            load, charge = material.read(1), electric.read(1)
            require(len(load) == len(charge) == 1, "Short terminal pointers")
            pointers[who] = (load[0], int.from_bytes(charge, "little", signed=True))
        require(all(reading in ALPHABET for reading in pointers.values()),
                "Unknown settled load-charge reading")
        placed = Counter()
        for owner, _, ix, _, _, _, words, ranks, es, _ in sorted(entries, key=lambda row: row[2]):
            material.seek(48 * ix)
            native = material.read(48)
            electric.seek(8 * ix)
            ee = ELECTRIC.unpack(electric.read(8))
            require(list(native[4:7]) == words and list(RANKS.unpack_from(native, 8)) == ranks
                    and list(ee) == es, f"Camera disagrees with native readings at {owner}")
            if (native[0], ee[5]) == NEUTRAL_TAG:
                # A neutral single that the sealed preparation placed. It is no product of a birth.
                served = [slot for slot, word in enumerate(words) if word >> 4 not in (3, 15)]
                require(pointers[owner] == NEUTRAL_TAG
                        and all(words[slot] >> 4 == 0 and words[slot] & 3 == 1 and es[slot] == 0
                                for slot in served),
                        "A neutral single of the preparation changed its reading or carried a current")
                placed["neutral singles placed by the sealed preparation"] += 1
                placed["completed contacts of a placed neutral single, each quiet with zero current"] += len(served)

    def all_peers_present(row):
        return all(peer in nodes for peer in row[4])

    counts = Counter(placed)
    histories = []
    controls = {}
    meters = {}
    for a, row in sorted(nodes.items()):
        _, _, _, _, neighbors, rev, words, ranks, es, _ = row
        for slot, word in enumerate(words):
            if word >> 4 != 1:
                continue
            b, back = neighbors[slot], rev[slot]
            if not (b in nodes and a < b):
                continue
            other = nodes[b]
            if not (all_peers_present(row) and all_peers_present(other)):
                counts["strict seams left out because a neighbour of an endpoint lies outside the camera"] += 1
                continue
            rank = ranks[slot]
            require(other[4][back] == a and other[5][back] == slot and other[7][back] == rank
                    and rank > 0 and {word, other[6][back]} == {18, 24} and es[slot] == -other[8][back],
                    "Strict birth lacks reciprocally endorsed source readings")
            after_birth = (es[5] + es[slot], other[8][5] + other[8][back])
            require(set(after_birth) == {-3, 0}, "Missing ordered charged/neutral birth comparison")
            charged, neutral = (a, b) if after_birth[0] == -3 else (b, a)
            counts["complete strict births"] += 1
            home = nodes[neutral]
            home_word = word if neutral == a else other[6][back]
            counts["neutral partner at the initially vacant endpoint"] += int(home_word == 24)
            observed = []
            for source_slot, depth in enumerate(home[7]):
                if home[6][source_slot] >> 4 == 3 or depth <= rank:
                    continue
                peer, reply = home[4][source_slot], home[5][source_slot]
                peer_row = nodes[peer]
                incoming = home[6][source_slot]
                peer_load = (incoming >> 2) & 3
                # A later contact of the neutral home that is no quiet service, or that carries a
                # current, stops the replay here. The producers of the archive write no such record.
                require(peer_row[4][reply] == neutral and peer_row[5][reply] == source_slot
                        and peer_row[7][reply] == depth and incoming == (4 * peer_load + 1)
                        and peer_row[6][reply] == (4 + peer_load)
                        and home[8][source_slot] == peer_row[8][reply] == 0,
                        "A later contact of a neutral partner moved its load or carried a current")
                peer_charge = peer_row[8][5] + sum(
                    peer_row[8][s] for s, d in enumerate(peer_row[7])
                    if 0 < d < depth and peer_row[6][s] >> 4 != 3
                )
                truth = (peer_load, peer_charge)
                require(truth in ALPHABET, "Uncalibrated peer reading")
                counts["later quiet contacts of a neutral partner"] += 1
                counts[f"later contacts with a peer that reads {truth}"] += 1
                observed.append((depth, peer, peer_load, peer_charge))
                if truth != NEUTRAL_TAG:
                    counts["later contacts in which an exchange would change the neutral home's reading"] += 1
                    if str(truth) not in controls:
                        witness = {"charged_owner": neutral, "birth_partner": charged,
                                   "birth_rank": rank, "quiet_rank": depth, "peer": peer,
                                   "peer_reading": truth}
                        controls[str(truth)] = {"neutral_home": neutral, "charged_partner": charged,
                                                "birth_rank": rank, "quiet_rank": depth, "peer": peer,
                                                "peer_reading": truth,
                                                "full_exchange_home_prediction": truth,
                                                "quiet_home_prediction": NEUTRAL_TAG}
                        meters[str(truth)] = neutral_herald(fresh_meter(witness, home_word & 3), truth)
            observed.sort()
            counts[f"complete births with {len(observed)} later neutral-partner contacts"] += 1
            counts["complete births with a later neutral-partner contact"] += int(bool(observed))
            # The settled pointers agree with the birth record: the neutral home reads load one and
            # charge zero, and its partner reads the other weak table entry.
            require(pointers[neutral] == NEUTRAL_TAG and pointers[charged] == BIRTH_TAG,
                    "The settled pointers disagree with the birth record on the neutral partner")
            counts["neutral partners whose settled pointers match the birth record"] += 1
            histories.append((neutral, charged, rank, observed))

    require(counts["complete strict births"]
            == counts["neutral partners whose settled pointers match the birth record"],
            "A complete birth lacks its terminal comparison")
    return {"release": RELEASE, "run": RUN, "run_manifest_sha256": RUN_SHA256,
            "camera": CAMERA, "camera_sha256": CAMERA_SHA256, "camera_center": camera["center"],
            "native_file_sha256": native_hashes, "pointer_count": len(pointers),
            "neutral_history_receipt_sha256": record_digest(histories),
            "counts": dict(counts), "named_control_opportunities": controls,
            "fresh_matched_observer_meters": meters}


def archive_check(run_directory):
    """Every strict birth of the run, read from the complete native arrays."""
    manifest = run_directory / "manifest.json"
    require(digest(manifest) == RUN_SHA256, "Unexpected archive digest")
    package = json.loads(manifest.read_text())
    names = ("rows.u8", "electric.i8", "neighbors.u32", "reverse.u8")
    hashes = {name: package["files"][f"{RUN}/material/{name}"]["sha256"] for name in names}
    material = run_directory / "material"
    require(all(digest(material / name) == hashes[name] for name in names),
            "A native array differs from the archive manifest")
    owners = package["owners"]
    rows = np.fromfile(material / "rows.u8", dtype=np.uint8).reshape(owners, 48)
    electric = np.fromfile(material / "electric.i8", dtype=np.int8).reshape(owners, 8).astype(np.int16)
    peers = np.fromfile(material / "neighbors.u32", dtype="<u4").reshape(owners, 3).astype(np.int64)
    back = np.fromfile(material / "reverse.u8", dtype=np.uint8).reshape(owners, 3).astype(np.int64)
    words = rows[:, 4:7].astype(np.int16)
    kind, own, other = words >> 4, words & 3, (words >> 2) & 3
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2").astype(np.int64)
    served = (kind == 0) | (kind == 1)
    settled_load, settled_charge = rows[:, 1].astype(np.int16), electric[:, 6]

    def every(condition, message):
        require(bool(np.all(condition)), message)

    # The settled pointers of the whole run lie in the declared alphabet.
    codes = np.unique(settled_load * 16 + settled_charge)
    every(np.isin(codes, [n * 16 + q for n, q in set(ALPHABET)]), "Unknown settled load-charge reading")

    # Each strict endpoint with its partner across the birth seam.
    a, slot = np.nonzero(kind == 1)
    b, reply = peers[a, slot], back[a, slot]
    every((peers[b, reply] == a) & (back[b, reply] == slot) & (kind[b, reply] == 1)
          & (depth[b, reply] == depth[a, slot]) & (depth[a, slot] > 0),
          "A strict seam is not endorsed by both owners")
    every((own[a, slot] + own[b, reply] == 2) & (own[a, slot] != 1) & (other[a, slot] == own[b, reply])
          & (rows[a, 0] == own[a, slot]) & (electric[a, slot] == -electric[b, reply]),
          "A strict seam is no birth from a vacancy and a double")
    every(np.bincount(a, minlength=owners) <= 1, "An owner holds two strict births")
    # The neutral partner is named by the settled pointers alone, then checked on the birth record.
    neutral = (settled_load[a] == 1) & (settled_charge[a] == 0)
    charged = (settled_load[a] == 1) & (settled_charge[a] == -3)
    every(neutral ^ charged, "A birth endpoint settles outside the two partner readings")
    home, born_at, partner = a[neutral], slot[neutral], b[neutral]
    every((settled_load[partner] == 1) & (settled_charge[partner] == -3),
          "The partner of a neutral birth endpoint is no charged single")
    every((electric[home, 5] + electric[home, born_at] == 0)
          & (electric[partner, 5] + electric[partner, reply[neutral]] == -3),
          "The birth record names another neutral partner")
    rank = depth[home, born_at]

    counts = Counter()
    counts["strict births"] = int(len(home))
    require(2 * len(home) == len(a), "A strict seam lacks its neutral partner")
    counts["neutral partner at the initially vacant endpoint"] = int(np.sum(rows[home, 0] == 0))
    later_per_birth = np.zeros(len(home), dtype=np.int64)
    for port in range(3):
        later = served[home, port] & (depth[home, port] > rank)
        mine, peer, answer = home[later], peers[home[later], port], back[home[later], port]
        when = depth[mine, port]
        # A later contact that is no quiet service at load one, that the peer does not endorse or
        # that carried a current stops the replay. The producers of the archive write no such record.
        every((kind[mine, port] == 0) & (own[mine, port] == 1) & (electric[mine, port] == 0),
              "A later contact of a neutral partner moved its load or carried a current")
        every((peers[peer, answer] == mine) & (back[peer, answer] == port) & (kind[peer, answer] == 0)
              & (depth[peer, answer] == when) & (own[peer, answer] == other[mine, port])
              & (other[peer, answer] == 1) & (electric[peer, answer] == 0),
              "A later contact of a neutral partner is not endorsed by its peer")
        charge = electric[peer, 5].copy()
        for earlier in range(3):
            before = served[peer, earlier] & (depth[peer, earlier] > 0) & (depth[peer, earlier] < when)
            charge += np.where(before, electric[peer, earlier], 0)
        load = other[mine, port]
        for n, q in sorted(set(ALPHABET)):
            hits = int(np.sum((load == n) & (charge == q)))
            counts[f"later contacts with a peer that reads {(n, q)}"] += hits
            if (n, q) != NEUTRAL_TAG:
                counts["later contacts in which an exchange would change the neutral home's reading"] += hits
        counts["later quiet contacts of a neutral partner"] += int(len(mine))
        later_per_birth += later
    require(sum(counts[f"later contacts with a peer that reads {reading}"] for reading in set(ALPHABET))
            == counts["later quiet contacts of a neutral partner"], "Uncalibrated peer reading")
    for number in range(3):
        counts[f"births with {number} later neutral-partner contacts"] = int(np.sum(later_per_birth == number))
    require(int(np.max(later_per_birth)) <= 2, "A neutral partner has more gateways than its cell")

    # Outside the primary pass: the booked terminal comparison exchanges some neutral partners
    # with a sibling stock and returns them. These counts state the limit of the claim.
    booked_slot = electric[home, 7]
    booked = booked_slot != -128
    away, gate = home[booked], booked_slot[booked].astype(np.int64)
    sibling = peers[away, gate]
    counts["neutral partners that a booked exchange of the terminal comparison moves and returns"] = int(len(away))
    counts["of those, homes that hold another reading on the outward leg"] = int(
        np.sum((settled_load[sibling] != 1) | (settled_charge[sibling] != 0)))
    every(electric[away, 4] == electric[away, gate], "A booked return left another seam value")
    counts["of those, neutral partners delivered to a receiver that applies a signed port exposure"] = int(
        np.sum((rows[away, 22] == 1) & (rows[away, 29] != 0)))

    # Neutral singles that the sealed preparation placed. They are no products of a birth.
    placed = (rows[:, 0] == 1) & (electric[:, 5] == 0)
    every((settled_load[placed] == 1) & (settled_charge[placed] == 0),
          "A neutral single of the preparation changed its reading")
    every((~served[placed]) | ((kind[placed] == 0) & (own[placed] == 1) & (electric[placed, :3] == 0)),
          "A neutral single of the preparation took part in a repair or carried a current")
    counts["neutral singles placed by the sealed preparation"] = int(np.sum(placed))
    counts["completed contacts of a placed neutral single, each quiet with zero current"] = int(np.sum(served[placed]))
    return {"release": RELEASE, "run": RUN, "run_manifest_sha256": RUN_SHA256, "owners": int(owners),
            "native_file_sha256": hashes, "counts": dict(counts)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    results = {"exact_selector": selector_check(),
               "level202_observer_records": camera_check(args.collider, args.run_directory),
               "level202_archive_records": archive_check(args.run_directory)}
    canonical = json.dumps(results, indent=2, sort_keys=True) + "\n"
    if args.verify:
        require(canonical == (HERE / "neutral-partner.json").read_text(), "Unexpected neutral-partner receipt")
        print("Verified every native column of the neutral single and the Level 202 neutral-partner receipt.")
    else:
        print(canonical, end="")
