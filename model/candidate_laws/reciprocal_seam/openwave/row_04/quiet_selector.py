"""Test the strict-descent selector on every stock column and a separate Level 202 camera."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest, sha256
from itertools import product
import json
from pathlib import Path
from struct import Struct

from model.experiments.joined_seam.replay import LOADS
from ...electric import CHARGE_THIRDS, ElectricField, SHARP_STOCKS, repair_terms, swap_term


HERE = Path(__file__).resolve().parent
RUN = "level202-r3000"
RELEASE = "20261203-electric-seams-v1"
RUN_SHA256 = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
CAMERA = "row9"
CAMERA_SHA256 = "c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be"
BIRTH_TAG = (1, -3)
RANKS = Struct("<3H")
ELECTRIC = Struct("8b")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def record_digest(value):
    return sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def score(loads):
    return sum(n * n for n in loads)


def sharp_spectrum_check():
    """Use the measured stock alphabet, not the quiet gate, to enumerate possible descents."""
    alphabet = tuple(zip(LOADS, CHARGE_THIRDS, strict=True))
    require([i for i, reading in enumerate(alphabet) if reading == BIRTH_TAG] == [5],
            "Charge-and-load detector no longer identifies a single native line")
    labels = tuple(product(range(len(alphabet)), repeat=2))
    result = Counter()
    swap_counterexamples = {}
    for i, j in labels:
        before = (alphabet[i], alphabet[j])
        loads = tuple(reading[0] for reading in before)
        admissible = {
            (a, b) for a, b in labels
            if LOADS[a] + LOADS[b] == sum(loads)
            and score((LOADS[a], LOADS[b])) < score(loads)
        }
        # The seed-independent proof is over load pairs. These independent native calls
        # check its application to all seven labels and different incoming link words.
        for flux in (-3, 0, 3):
            actual = repair_terms(i, j, flux)
            require(sum(Fraction(t.amplitude) ** 2 for t in actual) == 1,
                    "Native branch weights failed to close")
            if admissible:
                require(all((t.left, t.right) in admissible for t in actual),
                        "A claimed repair branch is not a strict descent")
                require(all(score((LOADS[t.left], LOADS[t.right])) == score(loads) - 2 for t in actual),
                        "A native strict branch missed the two-unit drop")
            else:
                require(all((alphabet[t.left], alphabet[t.right], t.flux) == (*before, flux) for t in actual),
                        "A non-enabled native service altered its sharp material or flux")
            require(all(CHARGE_THIRDS[t.left] + CHARGE_THIRDS[t.right] == sum(q for _, q in before)
                        and t.flux - flux == CHARGE_THIRDS[t.left] - before[0][1] for t in actual),
                    "Native branch violates the independent charge/current balance")
            result["native columns including incoming flux"] += 1
        result["strict input pairs" if admissible else "no-descent input pairs"] += 1
        if not admissible:
            swapped = swap_term(i, j, 0)
            after = (alphabet[swapped.left], alphabet[swapped.right])
            require(score(tuple(n for n, _ in after)) == score(loads), "A swap became a descending repair")
            require(sum(q for _, q in before) == sum(q for _, q in after), "Swap control breaks charge conservation")
            require(swapped.flux == after[0][1] - before[0][1], "Swap control breaks local Gauss continuity")
            if before != after:
                result["full exchanges that change a sharp reading without descent"] += 1
                if before[0] == BIRTH_TAG:
                    swap_counterexamples[before[1]] = {"peer": before[1], "native_home": before[0],
                                                       "full_exchange_home": after[0],
                                                       "full_exchange_current_thirds": swapped.flux,
                                                       "changed_score": 0}
    require(set(swap_counterexamples) == {(0, 0), (1, 0), (1, 1), (2, -3)},
            "Detector failed to tell moving, spreading, or doubling apart from retention")
    return {"counts": dict(result), "changed_law_arms_at_charged_home": [
        swap_counterexamples[peer] for peer in sorted(swap_counterexamples)]}


def fresh_meter(witness, born_before):
    """Fresh exact instrument on a named birth and its witness quiet booking.

    Three exterior calibration leaves supply the balanced field without
    taking part in the material services. This bench is not an archive read.
    The terminal decoder uses the actual stock pointer and the independent
    field-cut pointer, not the birth branch's charge label or current.
    """
    a, b, c = (witness[role] for role in ("charged_owner", "birth_partner", "peer"))
    require(len({a, b, c}) == 3, "The quiet comparison must use an independent peer")
    first, second = SHARP_STOCKS[born_before], SHARP_STOCKS[2 - born_before]
    labels = tuple(zip(LOADS, CHARGE_THIRDS, strict=True))
    third = labels.index(witness["peer_reading"])
    edges = ((a, b), (a, c), (a, -1), (b, -2), (c, -3))
    prepared = {(x, k): CHARGE_THIRDS[s] for x, k, s in ((a, -1, first), (b, -2, second), (c, -3, third))}

    def cut_thirds(field, owner):
        outward = field.enclosed((owner,))
        require(Fraction(outward).denominator == 1, "Unexpected partial charge in this sharp instrument")
        return int(outward)

    def pointers(field, left, right):
        return [(LOADS[left], cut_thirds(field, a)), (LOADS[right], cut_thirds(field, c))]

    result = {"both_heralds": {}}
    for mode in ("native", "full_exchange"):
        outcomes = Counter()
        for birth in repair_terms(first, second, 0):
            field = ElectricField(edges, prepared)
            field.apply_term(a, b, birth)
            initial = cut_thirds(field, a)
            before_edge = field.read(a, c)
            contact = (repair_terms(birth.left, third, before_edge) if mode == "native"
                       else (swap_term(birth.left, third, before_edge),))
            term, = contact
            field.apply_term(a, c, term)
            after = pointers(field, term.left, term.right)
            reading = tuple(tuple(n) for n in after)
            interpretation = labels[birth.left if mode == "native" else third]
            require(after[0] == interpretation, "Fresh independent field and stock pointers disagree")
            outcomes[(initial, reading)] += Fraction(birth.amplitude) ** 2
        require({initial for initial, _ in outcomes} == {-3, 0}, "Missing birth outcome")
        charged = [reading for (initial, reading), p in outcomes.items() if initial == -3 and p == Fraction(1, 2)]
        require(charged == [(BIRTH_TAG, witness["peer_reading"]) if mode == "native"
                            else (witness["peer_reading"], BIRTH_TAG)], "Missing charged-tag control")
        result["both_heralds"][mode] = [{"birth_charge_thirds": initial,
                                          "final_owner_and_peer": final,
                                          "weight": str(p)} for (initial, final), p in sorted(outcomes.items())]
    return result


def camera_check(collider, run_directory):
    """Decode all settled local meter readings before opening the strict-birth records."""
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
    require(native_hashes["rows.u8"] == camera["material_sha256"], "Unregistered camera material")
    require(all(digest(run_directory / "material" / name) == native_hashes[name] for name in names),
            "Native pointer arrays do not match the archive manifest")
    entries = camera["nodes"]
    alphabet = set(zip(LOADS, CHARGE_THIRDS, strict=True))
    nodes = {row[0]: row for row in entries}
    require(len(nodes) == len(entries), "Duplicate owner")

    def read_at(stream, width, index):
        stream.seek(width * index)
        result = stream.read(width)
        require(len(result) == width, "Short observer record")
        return result

    with (run_directory / "material/rows.u8").open("rb") as material, \
         (run_directory / "material/electric.i8").open("rb") as electric:
        # This pass reads only the settled pointers. In particular, neither the
        # source address/collar, initial electric reference nor service ranks enter it.
        pointers = {}
        for who, _, ix, *_ in sorted(entries, key=lambda row: row[2]):
            material.seek(48 * ix + 1)
            electric.seek(8 * ix + 6)
            load, charge = material.read(1), electric.read(1)
            require(len(load) == len(charge) == 1, "Short terminal pointers")
            pointers[who] = (load[0], int.from_bytes(charge, "little", signed=True))
        pointer_receipt = record_digest(sorted(pointers.items()))
        require(all(reading in alphabet for reading in pointers.values()),
                "Unknown settled load-charge reading")

        # Separately bind the supplied local appointment words to the native rows.
        for owner, _, ix, _, _, _, words, ranks, es, _ in sorted(entries, key=lambda row: row[2]):
            native = read_at(material, 48, ix)
            ee = ELECTRIC.unpack(read_at(electric, 8, ix))
            depth = RANKS.unpack_from(native, 8)
            require(list(native[4:7]) == words and list(depth) == ranks and list(ee) == es,
                    f"Camera disagrees with native readings at {owner}")

    def all_peers_present(row):
        return all(peer in nodes for peer in row[4])

    counts = Counter()
    histories = []
    by_controls = {}
    prepared_arms = {}
    for a, row in sorted(nodes.items()):
        _, _, _, _, neighbors, rev, words, ranks, es, _ = row
        for slot, word in enumerate(words):
            if word >> 4 != 1:
                continue
            b, back = neighbors[slot], rev[slot]
            if not (b in nodes and a < b):
                continue
            other = nodes[b]
            counts["strict seams with both endpoints visible"] += 1
            if not (all_peers_present(row) and all_peers_present(other)):
                counts["strict seams excluded for incomplete later-appointment boundary"] += 1
                continue
            rank = ranks[slot]
            require(other[4][back] == a and other[5][back] == slot and other[7][back] == rank
                    and rank > 0 and {word, other[6][back]} == {18, 24} and es[slot] == -other[8][back],
                    "Strict birth lacks reciprocally endorsed source readings")
            # The birth tag comes from initial charge and this birth flux only.
            after_birth = (es[5] + es[slot], other[8][5] + other[8][back])
            require(set(after_birth) == {-3, 0}, "Missing ordered charged/neutral birth comparison")
            born, partner = (a, b) if after_birth[0] == -3 else (b, a)
            counts["complete strict births"] += 1
            source_word = word if born == a else other[6][back]
            initially_vacant = source_word == 24
            counts["fresh carrier at initially vacant endpoint"] += int(initially_vacant)
            observed = []
            born_row = nodes[born]
            for source_slot, depth in enumerate(born_row[7]):
                if born_row[6][source_slot] >> 4 == 3 or depth <= rank:
                    continue
                peer, reply = born_row[4][source_slot], born_row[5][source_slot]
                peer_row = nodes[peer]
                incoming = born_row[6][source_slot]
                peer_load = (incoming >> 2) & 3
                require(peer_row[4][reply] == born and peer_row[5][reply] == source_slot
                        and peer_row[7][reply] == depth and incoming == (4 * peer_load + 1)
                        and peer_row[6][reply] == (4 + peer_load)
                        and born_row[8][source_slot] == peer_row[8][reply] == 0,
                        "An authenticated later quiet contact violated the premise or predicted current")
                peer_charge = peer_row[8][5] + sum(
                    peer_row[8][s] for s, d in enumerate(peer_row[7])
                    if 0 < d < depth and peer_row[6][s] >> 4 != 3
                )
                counts["later charged-owner quiet contacts"] += 1
                truth = (peer_load, peer_charge)
                require(truth in alphabet, "Uncalibrated peer reading")
                observed.append((depth, peer, peer_load, peer_charge))
                if truth != BIRTH_TAG:
                    counts["later contacts whose moved branch is visible to the charged-owner meter"] += 1
                    if str(truth) not in by_controls:
                        witness = {"charged_owner": born, "birth_partner": partner,
                        "birth_rank": rank, "quiet_rank": depth, "peer": peer, "peer_reading": truth,
                        "full_exchange_home_prediction": truth, "quiet_home_prediction": BIRTH_TAG}
                        by_controls[str(truth)] = witness
                        prepared_arms[str(truth)] = fresh_meter(witness, source_word & 3)
            observed.sort()
            counts[f"complete births with {len(observed)} later charged-owner contacts"] += 1
            if initially_vacant and observed:
                counts["fresh carrier at initially vacant endpoint with later contact"] += 1
            require(pointers[born] == BIRTH_TAG and pointers[partner] == (1, 0),
                    "Blind settled meter disagrees with the source-selected tag")
            counts["complete births confirmed by blind terminal pointers"] += 1
            histories.append((born, partner, rank, observed))

    return {"release": RELEASE, "run": RUN, "run_manifest_sha256": RUN_SHA256,
            "camera": CAMERA, "camera_sha256": CAMERA_SHA256, "camera_center": camera["center"],
            "native_file_sha256": native_hashes, "pointer_count": len(pointers),
            "blind_pointer_receipt_sha256": pointer_receipt,
            "complete_history_receipt_sha256": record_digest(histories),
            "counts": dict(counts), "named_control_opportunities": by_controls,
            "fresh_matched_observer_meters": prepared_arms}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    results = {"exact_selector": sharp_spectrum_check(), "level202_observer_records": camera_check(args.collider, args.run_directory)}
    canonical = json.dumps(results, indent=2, sort_keys=True) + "\n"
    if args.verify:
        require(canonical == (HERE / "quiet-selector.json").read_text(), "Unexpected sharp-selector receipt")
        print("Verified all sharp columns and matched the blinded Level 202 terminal-pointer receipt.")
    else:
        print(canonical, end="")
