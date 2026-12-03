"""Test distinguishable fixed-load preparations on one observer's sharp journal.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.cosmology import PIXEL_AREA
from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
from ...engine import native_inputs
from ...particles.source_intervention import journals
from ..row_30.cross_level import central_reads, enrolled_graph, level202_rows


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
WORDS = tuple(product(range(3), repeat=5))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def choose_pairs(receiver, domain, neighbors):
    """Greedy disjoint enrolled seams, fixed without consulting the payload."""
    used = {receiver}
    pairs = []
    for home in sorted(domain):
        if home in used:
            continue
        for peer in neighbors(home).values():
            if peer in domain and peer not in used:
                pairs.append((home, peer))
                used.update((home, peer))
                break
    return pairs


def encoded(pairs, word):
    return {owner: load for (a, b), digit in zip(pairs, word, strict=True)
            for owner, load in ((a, digit), (b, 2-digit))}


def decode(pairs, received):
    for a, b in pairs:
        require(received[a] + received[b] == 2, "Fixed pair load was not received")
    return tuple(received[a] for a, _ in pairs)


def full_sphere(work, table, exe, level):
    receiver = 13
    native = NativePreparation(work, table, level=level, seed=2026120113, release="20261201-coupled-v2")
    archive_path = archived_run_path(f"level{level}-seed{native.seed}.npz")
    with np.load(archive_path, allow_pickle=False) as archive:
        base, _ = journals(native, native.untreated, exe, work)
        require(np.array_equal(base, archive["first_receipts"]) and
                np.array_equal(native.untreated, archive["primary_rows"]), "Baseline differs")
    accessible = set(map(int, np.flatnonzero(base[receiver] != 65535)))
    ports, _ = native_inputs(native.graph, native.reverse, native.untreated)
    pairs = choose_pairs(receiver, accessible, lambda o: dict(ports[o]))
    words_read = set()
    total_loads = set()

    def acquire(selected, word):
        settings = {o: (value, -1, -1, -1) for o, value in encoded(selected, word).items()}
        rows = native.run(settings)
        history, _ = journals(native, rows, exe, work)
        require(np.array_equal(history & 0xfff3, base & 0xfff3),
                "A recipient, ingress or arrival version changed under encoding")
        measured = {o: int(history[receiver,o] >> 2) & 3 for o in accessible}
        return decode(selected, measured), int(rows[:,0].sum())

    for word in WORDS:
        decoded, total = acquire(pairs[:5], word)
        require(decoded == word, "Receiver decoded a different sender message")
        words_read.add(decoded)
        total_loads.add(total)
    require(len(words_read) == len(WORDS) and len(total_loads) == 1, "Word or load mismatch")
    for shift in range(3):
        pattern = tuple((j+shift)%3 for j in range(len(pairs)))
        require(acquire(pairs, pattern)[0] == pattern, "Full-length test word failed")
    n = len(ports)
    return {"level": level, "receiver": receiver, "owners": n, "reach_at_seal":len(accessible),
            "baseline_journal_sha256":sha256(base.tobytes()).hexdigest(),
            "five_test_seams":pairs[:5], "distinct_messages_decoded":len(words_read),
            "whole_sphere_total_initial_load_across_the_five_pair_test":total_loads.pop(),
            "reader_using_only_the_five_pair_sums_distinct_outputs":1,
            "disjoint_accessible_preparation_seams":len(pairs), "full_length_patterns_checked":3,
            "guaranteed_fixed_load_alphabet_nats":round(len(pairs)*math.log(3),6),
            "whole_screen_quarter_area_if_calibration_imposed_nats":round(n*float(PIXEL_AREA)/4,6)}


def slice_prefix(folder):
    runs = archived_run_path("level202-r3000/level202-central.json").parent
    receipt = json.loads((runs / "level202-central.json").read_text())
    receiver = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    window = 8
    actual = central_reads(runs / receipt["journal"], receipt, max_version=window)
    row = level202_rows(folder, receipt)
    neighbors = enrolled_graph(row)
    generations = {receiver: 0}
    front = {receiver}
    for version in range(1,window+1):
        front = {peer for o in front for peer in neighbors(o).values()} - generations.keys()
        generations.update(dict.fromkeys(front,version))
    require(generations == {o:v for o,(v,_,_) in actual.items()}, "Wrong causal domain")
    for o, (version, slot, load) in actual.items():
        peers, record = row(o)
        depth = record[8:14].view("<u2")
        first = min(neighbors(o), key=lambda s:depth[s])
        peer = peers[first]
        other_ports, other = row(peer)
        require((record[4+first] & 3) == (other[4+other_ports.index(o)] >> 2 & 3) == load,
                "Original receiver and source endpoint observations differ")
        if o == receiver:
            require(version == 0 and slot == 3, "Incorrect self receipt")
    pairs = choose_pairs(receiver, set(actual), neighbors)[:5]
    owners = sorted(actual)
    index = {o:i for i,o in enumerate(owners)}
    home, peer = zip(*((index[o],index[p]) for o in owners for p in neighbors(o).values() if p in index))
    directed = np.array(home), np.array(peer)
    tags = [o for pair in pairs for o in pair]
    targets = np.array([index[o] for o in tags])
    tag_numbers = np.arange(len(tags))

    def receive(sent):
        # Projection of the versioned journal union onto these ten origin labels.
        # Every tag has a unique originating measurement. Zero denotes absence.
        seen = np.zeros((len(owners), len(tags)), dtype=np.uint8)
        seen[targets, tag_numbers] = [sent[o]+1 for o in tags]
        for _ in range(window):
            new = seen.copy()
            np.maximum.at(new, directed[0], seen[directed[1]])
            seen = new
        values = seen[index[receiver]]
        require(np.all(values > 0), "Selected tag did not arrive by the cutoff")
        return {o:int(v)-1 for o,v in zip(tags,values,strict=True)}

    baseline = {o:actual[o][2] for o in tags}
    require(receive(baseline) == baseline, "Projected relay failed the archived observation")
    readouts = set()
    for word in WORDS:
        decoded = decode(pairs, receive(encoded(pairs, word)))
        require(decoded == word, "Projected regional message did not decode")
        readouts.add(decoded)
    return {"level":202, "receiver":receipt["observer_native_address"], "version_cutoff":window,
            "archived_origins_at_cutoff":len(actual), "journal_sha256":receipt["journal_file_sha256"],
            "five_test_seams_native_offsets":pairs, "distinct_projected_messages_decoded":len(readouts),
            "total_encoded_load":10, "distinct_pair_sum_only_readouts":1,
            "acquisition":"Counterfactual sharp-tag relay on authenticated safe-core links through version 8."}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level202_material", type=Path)
    cli.add_argument("--tables", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        scratch = Path(tmp)
        table = args.tables or build_table(scratch)
        exe = scratch / "scheduled"
        subprocess.run(["c++","-std=c++17","-O3",RUNS/"scheduled.cpp","-o",exe], check=True)
        whole = []
        for level in (1,2):
            work = scratch / str(level)
            work.mkdir()
            whole.append(full_sphere(work, table, exe, level))
    result = {"full_spheres": whole, "certified_slice": slice_prefix(args.level202_material)}
    serial = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(serial == (HERE/"prepared-messages.json").read_text(), "Receipt differs")
    else:
        print(serial, end="")


if __name__ == "__main__":
    main()
