"""Reconstruct both electric receiver records from the published chart alone."""

import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path
from struct import iter_unpack


def audit(directory):
    raw = (directory / "manifest.json").read_bytes()
    chart = json.loads(raw)
    ticks = chart["ticks"]
    if chart["field_step"] != "1/3" or chart["initial_face_field"] != 0 or chart["denominator"] != "9^tick":
        raise ValueError("Unrecognized field calibration")
    for name in ("ticks.ndjson", "offsets.u64"):
        path = directory / name
        with path.open("rb") as source:
            if (path.stat().st_size != chart["files"][name]["bytes"]
                    or file_digest(source, "sha256").hexdigest() != chart["files"][name]["sha256"]):
                raise ValueError("Recorded field file differs from the manifest")
    offsets = [x[0] for x in iter_unpack("<Q", (directory/"offsets.u64").read_bytes())]
    if len(offsets) != ticks+2:
        raise ValueError("Incomplete tick index")
    edges = {(int(a), int(b)): int(v) for a,b,v in chart["chart_edges_and_initial_outward_thirds"]}
    incidence = {}
    for face_id, vertices in enumerate(chart["declared_faces_by_offset"]):
        face = list(map(int, vertices))
        if len(set(face)) != len(face):
            raise ValueError("Repeated vertex on a registered boundary")
        for a,b in zip(face, face[1:]+face[:1], strict=True):
            edge = (min(a,b), max(a,b))
            if edge not in edges:
                raise ValueError("Face leaves the observed chart")
            incidence.setdefault(edge, []).append((face_id, 1 if a<b else -1))
    # The face field can be eliminated. This gives a seam-only second-order
    # recurrence that also agrees at the first step with a zero initial face field.
    face_count = len(chart["declared_faces_by_offset"])
    initial = dict(edges)
    previous = {}
    receivers = [tuple(map(int, pair)) for pair in chart["receivers_by_offset"]]
    first_contrast = [None] * len(receivers)
    scale = 1
    with (directory/"ticks.ndjson").open("rb") as stream:
        for tick in range(ticks+1):
            if stream.tell() != offsets[tick]:
                raise ValueError("Tick index begins at a different record")
            sample = json.loads(stream.readline())
            if stream.tell() != offsets[tick+1] or sample["tick"] != tick:
                raise ValueError("Tick index ends at a different record")
            outward = [int(v, 16) for v in sample["outward_numerators_hex"]]
            peer = [int(v, 16) for v in sample["peer_numerators_hex"]]
            if outward != [edges[e] for e in receivers] or outward != [-v for v in peer]:
                raise ValueError(f"Receiver or reciprocal sign differs at field tick {tick}")
            for i, e in enumerate(receivers):
                if first_contrast[i] is None and outward[i] != scale*initial[e]:
                    first_contrast[i] = {"tick":tick, "numerator":str(outward[i]), "denominator":str(scale)}
            if tick == ticks:
                if stream.read(1):
                    raise ValueError("Additional unindexed observations")
                break
            circulation = [0]*face_count
            for edge, faces in incidence.items():
                for face, direction in faces:
                    circulation[face] += direction*edges[edge]
            following = {}
            for edge, value in edges.items():
                laplacian = sum(direction*circulation[f] for f,direction in incidence.get(edge, ()))
                following[edge] = (9*value if tick==0 else 18*value-81*previous[edge]) - laplacian
            previous, edges = edges, following
            scale *= 9
    return {"release":"20261203-electric-seams-v1", "run":"level202-r3000",
            "field_manifest_sha256":sha256(raw).hexdigest(),"ticks_reconstructed":ticks,
            "signed_receiver_pairs_checked":(ticks+1)*len(receivers),
            "enrolled_seams":len(edges),"closed_faces":face_count,
            "first_changes_from_initial_in_thirds":first_contrast}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(audit(parser.parse_args().directory), indent=2, allow_nan=False))
