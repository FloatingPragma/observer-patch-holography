"""Obtain two banks of signed comparisons from the Collider and check the release."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RER = HERE.parents[5]
COLLIDER = RER.parent / "large-defect-collider"
PREREG = json.loads((HERE / "PREREG.json").read_text())
LEVEL1 = "level1-seed2026120113.npz"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(condition, description):
    if not condition:
        raise ValueError(description)


def check_inputs(collider=COLLIDER):
    require(digest(HERE / "PREREG.json") ==
            "ecca71478d2eb90e5356d29c2961f268b5a945a564aa478f9a505a19938e0e7a", "design lock")
    for key, expected in PREREG["files"].items():
        root, relative = (key.split("/", 1) if "/" in key else (".", key))
        path = {".": HERE, "S": LAW, "L": collider}[root] / relative
        require(digest(path) == expected, f"wrong input or source revision: {key}")


def check_mount(archive):
    """Optional full release comparison. Neither a drive nor a network is needed for replay."""
    for run, track in PREREG["tracks"].items():
        require(digest(archive / run / "manifest.json") == track["manifest_sha256"], run)
    require(digest(archive / "level1" / LEVEL1) == digest(LAW / "runs" / LEVEL1),
            "small sphere differs from release")
    from model.candidate_laws.reciprocal_seam.openwave.row_09.verify_shard_weight import verify
    verify(archive / "level202-r3000" / "material")


def small_camera():
    with np.load(LAW / "runs" / LEVEL1, allow_pickle=False) as sphere:
        rows, ports, field, peers, backs = [
            sphere[key] for key in ("primary_rows", "mouths", "electric", "neighbors", "reverse")
        ]
    cells = []
    for i, row in enumerate(rows):
        ranks = row[8:14].view("<u2")
        cells.append(dict(
            offset=i, mouths=ports[i].tolist(), electric=field[i].tolist(),
            neighbors=[dict(slot=s, offset=int(owner), reverse_slot=int(backs[i, s]),
                            service_rank=int(ranks[s]), service_receipt=int(row[4+s]))
                       for s, owner in enumerate(peers[i])]))
    return dict(run="level1", release=PREREG["release"], cells=cells)


def take_columns(collider=COLLIDER):
    check_inputs(collider)
    request = dict(small=small_camera(), tracks=PREREG["tracks"])
    raw = subprocess.run(["node", str(collider / "tools/neutral-tags.mjs"), "--both"],
                         input=json.dumps(request), capture_output=True, text=True)
    require(raw.returncode == 0, raw.stderr)
    results = json.loads(raw.stdout)
    require(len(results) == 2, "number of runs")
    # Keep one copy of each shared calibration. Compare before deduplicating.
    tracks = {}
    for run, settings in zip(("level202-r3000", "level1"), results, strict=True):
        require([r["winding"] for r in settings] == PREREG["opening"]["windings"], "winding")
        shared = {k: v for k, v in settings[0].items()
                  if k not in ("before", "flight", "after", "calls", "winding", "run")}
        require(len(shared["records"]) == 16, "missing outcomes")
        for r in settings:
            require(r["run"] == run and all(r[k] == v for k, v in shared.items()),
                    "inconsistent camera, birth or vertex")
        shared["settings"] = [{k: v for k, v in r.items() if k not in shared and k != "run"}
                              for r in settings]
        tracks[run] = shared
    return dict(tracks=tracks, release=PREREG["release"],
                preregistration=digest(HERE / "PREREG.json"),
                collider_sha256={path: digest(collider / path) for path in
                                 ("tools/neutral-tags.mjs", "docs/LSS/neutral-tags.js")})
