"""Compare conserved colour-centre reads with three posted seam banks."""

import argparse
from collections import defaultdict, deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..archive_colour_families import measure as archive
from .history_triality import cycle_certificate, measured_faces, reduce_constraint, verify_cycles


OUT = Path(__file__).with_name("third-booking-triality.json")
WINDOWS = {"first_500": (0, 498), "last_500": (500, 998), "all_1000": (0, 998)}


def basis(features, certificate):
    dates = features.shape[1]
    pivots = {}
    for cycle in certificate["witness_cycles"]:
        row = np.zeros(len(features), dtype=int)
        for edge, orientation in cycle:
            row[edge // dates] += orientation
        assert reduce_constraint(pivots, row)
    return pivots


def first_permitted_profile(features, certificate, owners):
    """Set the first free face coordinate to one, solving the cycle equations."""
    pivots = basis(features, certificate)
    profile = np.zeros(len(features), dtype=int)
    free = next(face for face in range(len(features)) if face not in pivots)
    profile[free] = 1
    for face in sorted(pivots, reverse=True):
        profile[face] = -(pivots[face] @ profile) % 3
    assert all(np.sum(profile[owners == owner]) % 3 == 0 for owner in set(owners))
    return profile


def fit_history_reads(features, profile):
    """Build one common decoder by propagation from a zero per component."""
    graph = defaultdict(list)
    for face, dated_pairs in enumerate(features):
        value = int(profile[face])
        for a, b in dated_pairs:
            graph[int(a)].append((int(b), -value))
            graph[int(b)].append((int(a), value))
    decoder = {}
    for root in graph:
        if root in decoder:
            continue
        decoder[root] = 0
        queue = deque([root])
        while queue:
            current = queue.popleft()
            for peer, delta in graph[current]:
                expected = (decoder[current] + delta) % 3
                if peer in decoder:
                    assert decoder[peer] == expected
                else:
                    decoder[peer] = expected
                    queue.append(peer)
    return decoder


def compare_held(features, profile, decoder):
    counts = {"bookings": 0, "one_history_enrolled": 0, "both_histories_enrolled": 0, "matching": 0}
    nonzero = counts.copy()
    for face, dated_pairs in enumerate(features):
        value = int(profile[face])
        for a, b in dated_pairs:
            at_left, at_right = a in decoder, b in decoder
            enrolled = at_left and at_right
            agrees = enrolled and (decoder[a] - decoder[b]) % 3 == value
            counts["bookings"] += 1
            counts["one_history_enrolled"] += int(at_left != at_right)
            counts["both_histories_enrolled"] += int(enrolled)
            counts["matching"] += int(agrees)
            if value:
                nonzero["bookings"] += 1
                nonzero["one_history_enrolled"] += int(at_left != at_right)
                nonzero["both_histories_enrolled"] += int(enrolled)
                nonzero["matching"] += int(agrees)
    return {"all_faces": counts, "nonzero_faces": nonzero}


def run():
    pairs, faces, sign_bits, terminal_bits = measured_faces()
    oldest = pairs[:, :-1] // 256
    middle = pairs[:, :-1] % 256
    newest = pairs[:, 1:] % 256
    np.testing.assert_array_equal(middle, pairs[:, 1:] // 256)
    population = np.array([value.bit_count() for value in range(256)])
    triples = {
        "oldest_at_least_four": pairs[:, 1:] * 2 + (population[oldest] >= 4),
        "oldest_count": pairs[:, 1:] * 9 + population[oldest],
        "middle_count": (oldest * 256 + newest) * 9 + population[middle],
        "newest_count": pairs[:, :-1] * 9 + population[newest],
        "all_bytes": pairs[:, :-1] * 256 + newest,
    }
    owners = np.array([face["archive_row"] for face in faces])
    summaries, all_byte_certificates = {}, {}
    for meter, features in triples.items():
        summaries[meter] = {}
        for name, (lo, hi) in WINDOWS.items():
            certificate = cycle_certificate(features, lo, hi)
            verify_cycles(features, certificate)
            summary = {key: value for key, value in certificate.items() if key != "witness_cycles"}
            summary["signed_cycle_sha256"] = sha256(
                json.dumps(certificate["witness_cycles"], separators=(",", ":")).encode()
            ).hexdigest()
            summaries[meter][name] = summary
            if meter == "all_bytes":
                all_byte_certificates[name] = certificate

    blocks = triples["all_bytes"]
    reading_examples = {}
    # The persistent control reads +1 at a single oriented seam.
    row, seam = 7_940_505, 3
    persistent = np.zeros(len(faces), dtype=int)
    for index, face in enumerate(faces):
        if face["archive_row"] == row:
            positive, negative = face["positive_and_negative_seam"]
            persistent[index] = (int(positive == seam) - int(negative == seam)) % 3
    assert np.count_nonzero(persistent) == 2
    for name in ("first_500", "all_1000"):
        lo, hi = WINDOWS[name]
        profile = first_permitted_profile(blocks, all_byte_certificates[name], owners)
        np.testing.assert_array_equal(profile, persistent)
        decoder = fit_history_reads(blocks[:, lo:hi], profile)
        checked = compare_held(blocks[:, lo:hi], profile, decoder)
        for counts in checked.values():
            assert counts["bookings"] == counts["both_histories_enrolled"] == counts["matching"]
        record = {
            "classes": [{**face, "class": int(value)} for face, value in zip(faces, profile, strict=True) if value],
            "history_reads": len(decoder),
            "checks_on_enrolled_window": checked,
        }
        if name == "first_500":
            start, stop = WINDOWS["last_500"]
            record["checks_on_held_window"] = compare_held(blocks[:, start:stop], profile, decoder)
        reading_examples[name] = record

    return {
        "archive_excerpt_sha256": sha256(archive.RECEIPT.read_bytes()).hexdigest(),
        "verified_unlike_sign_bits": sign_bits,
        "verified_terminal_bits": terminal_bits,
        "windows_inclusive_sweeps": {key: [lo + 1, hi + 2] for key, (lo, hi) in WINDOWS.items()},
        "mixed_faces": faces,
        "cycle_readings": summaries,
        "nonzero_decoder_controls": reading_examples,
        "matched_persistent_control": {"archive_row": row, "oriented_positive_seam": seam},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(OUT.read_text()):
        raise SystemExit("Third-booking triality differs from the recorded comparison")
    for meter, windows in result["cycle_readings"].items():
        print(meter, [window["face_constraint_rank_mod_3"] for window in windows.values()])
    print(result["nonzero_decoder_controls"]["first_500"]["checks_on_held_window"])
