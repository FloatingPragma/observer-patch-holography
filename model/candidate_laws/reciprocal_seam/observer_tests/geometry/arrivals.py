"""Predict a fixed receiver's first arrivals from two independently read gateway maps.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
from collections import Counter, deque
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
RECEIVER = 13


def distances(peers, allowed):
    steps = {RECEIVER: 0}
    queue = deque([RECEIVER])
    while queue:
        i = queue.popleft()
        for s, peer in enumerate(peers[i]):
            j = int(peer)
            if allowed[i, s] and j not in steps:
                steps[j] = steps[i] + 1
                queue.append(j)
    return steps


def test(level):
    path = archived_run_path(f"level{level}-seed2026120113.npz")
    manifest = json.loads(archived_run_path("manifest.json").read_text())
    expected = next(item["archive_sha256"] for item in manifest["runs"] if item["level"] == level)
    with path.open("rb") as source:
        if file_digest(source, "sha256").hexdigest() != expected:
            raise ValueError("Native archive checksum mismatch")
    with np.load(path, allow_pickle=False) as archive:
        peers, reverse = archive["neighbors"], archive["reverse"]
        raw = archive["primary_rows"]
        words = archive["first_receipts"][RECEIVER]
    observed_ports = raw[:, 4:7] >> 4
    agreed = (observed_ports == 0) | (observed_ports == 1)
    if not np.array_equal(agreed, agreed[peers, reverse]):
        raise ValueError("Endpoint enrollment differs")
    full = distances(peers, np.ones_like(agreed))
    admitted = distances(peers, agreed)
    held = range(1, len(words), 2)
    exact = Counter()
    extra = Counter()
    example = None
    for origin in held:
        if origin == RECEIVER:
            continue
        version = None if words[origin] == 65535 else int(words[origin] >> 4)
        if version is not None and int((words[origin] >> 2) & 3) != int(raw[origin, 0]):
            raise ValueError("Origin reading differs")
        exact["checked_remote_origins"] += 1
        exact["all_native_seams_correct"] += version == full[origin]
        exact["mutually_enrolled_seams_correct"] += version == admitted.get(origin)
        if version is None:
            exact["unreachable"] += 1
        else:
            extra[version - full[origin]] += 1
            if full[origin] < version and (example is None or version-full[origin] > example["extra_versions"]):
                example = dict(origin=origin, native_distance=full[origin], recorded_version=version,
                               enrolled_distance=admitted[origin], extra_versions=version-full[origin])
    if exact["mutually_enrolled_seams_correct"] != exact["checked_remote_origins"]:
        raise ValueError("Geometry prediction failed on an archived tag")
    return dict(level=level, receiver=RECEIVER, owners=len(words), source_archive_sha256=expected,
                counts=dict(exact), excess_versions_over_native_distance=dict(sorted(extra.items())),
                largest_observed_delay_example=example)


if __name__ == "__main__":
    data = {
        "release": "20261201-versioned-v3", "seed": 2026120113,
        "selection": "Fixed native receiver 13, odd external origin IDs. Both distance rules use only the geometry and paired gateway enrollment. No arrival versions fit parameters.",
        "observable": "First received sharply tagged origin value and its receiver journal version, or absence at seal.",
        "scope": "Gateway distances and journal versions have no measured conversion to physical distance or proper time in this test.",
        "results": [test(level) for level in (1, 2, 3, 4)],
    }
    (HERE / "results.json").write_text(json.dumps(data, indent=2) + "\n")
    for row in data["results"]:
        print(row["level"], row["counts"], row["largest_observed_delay_example"])
